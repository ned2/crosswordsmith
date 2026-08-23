"""CLI conventions (spec §8), driven via subprocess — calling app() in-process
raises SystemExit even on success (S1)."""

import json
import subprocess
import sys
import builtins
from pathlib import Path

import pytest

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = Path(__file__).parent / "golden"
NATIVE = FIXTURES / "bundled_17.native.json"


def run(*args, stdin: str | None = None, cwd: Path | None = None):
    return subprocess.run(
        [sys.executable, "-m", "xword.cli", *args],
        input=stdin,
        capture_output=True,
        text=True,
        cwd=cwd,
    )


def test_bare_xword_prints_usage_to_stderr_nonzero():
    result = run()
    assert result.returncode != 0
    assert result.stdout == ""
    assert "Usage" in result.stderr or "usage" in result.stderr.lower()


def test_view_positional_file():
    result = run("view", str(NATIVE))
    assert result.returncode == 0
    assert result.stdout.startswith("┌")
    assert result.stderr == ""


def test_view_stdin_matches_positional():
    piped = run("view", stdin=NATIVE.read_text())
    positional = run("view", str(NATIVE))
    assert piped.returncode == 0
    assert piped.stdout == positional.stdout


def test_piped_stdout_has_no_ansi():
    result = run("view", str(NATIVE))
    assert "\x1b" not in result.stdout


def test_from_overrides_detection():
    # forcing the wrong format must fail loudly, proving --from wins
    result = run("view", "--from", "ipuz", str(NATIVE))
    assert result.returncode == 1
    assert result.stdout == ""
    assert "ipuz" in result.stderr


def test_bad_format_value_is_a_parse_error():
    result = run("view", "--from", "sudoku", str(NATIVE))
    assert result.returncode != 0
    assert result.stdout == ""


def test_puz_input_format_is_available(fixtures):
    pytest.importorskip("pypuz")
    result = run("view", "--from", "puz", str(fixtures / "s8_plain.puz"))
    assert result.returncode == 0
    assert result.stdout.startswith("S8 Plain\n")
    assert "Self-made clue 1" in result.stdout


def test_malformed_puz_extension_is_a_clean_cli_error(tmp_path, fixtures):
    pytest.importorskip("pypuz")
    from pypuz.file_types import puz

    source = puz.load((fixtures / "s8_rebus.puz").read_bytes())
    source.extensions.pop(puz.Extensions.RebusSolutions)
    malformed = tmp_path / "malformed-rebus.puz"
    malformed.write_bytes(source.tobytes())

    result = run("view", "--from", "puz", str(malformed))

    assert result.returncode == 1
    assert result.stdout == ""
    assert "invalid .puz input" in result.stderr
    assert "Traceback" not in result.stderr


def test_missing_puz_extra_is_one_actionable_cli_error(monkeypatch, capsys, fixtures):
    from xword import cli

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "pypuz" or name.startswith("pypuz."):
            raise ImportError("No module named 'pypuz'")
        return real_import(name, *args, **kwargs)

    for name in list(sys.modules):
        if name == "pypuz" or name.startswith("pypuz."):
            monkeypatch.delitem(sys.modules, name)
    monkeypatch.setattr(builtins, "__import__", fake_import)
    monkeypatch.setattr(
        sys,
        "argv",
        ["xword", "view", "--from", "puz", str(fixtures / "s8_plain.puz")],
    )
    with pytest.warns(UserWarning, match="Cyclopts application invoked"):
        with pytest.raises(SystemExit) as excinfo:
            cli.main()
    assert excinfo.value.code == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "pip install 'xword[puz]'" in captured.err


def test_to_puz_is_read_only_and_names_kotwords():
    result = run("convert", "--to", "puz", str(NATIVE))
    assert result.returncode == 1
    assert result.stdout == ""
    assert "read-only" in result.stderr
    assert "kotwords" in result.stderr


def test_unrecognised_input_suggests_from():
    result = run("view", stdin="hello world")
    assert result.returncode == 1
    assert result.stdout == ""
    assert "--from" in result.stderr


def test_missing_file_is_a_parse_error(tmp_path):
    result = run("view", str(tmp_path / "nope.json"))
    assert result.returncode != 0
    assert result.stdout == ""


def test_out_written_on_success(tmp_path):
    out = tmp_path / "view.txt"
    result = run("view", str(NATIVE), "--out", str(out))
    assert result.returncode == 0
    assert result.stdout == ""
    # --out uses the pinned-width capture, so it matches the golden exactly
    assert out.read_text() == (GOLDEN / "view_bundled_17_solved.txt").read_text()


def test_out_not_written_on_failure(tmp_path):
    out = tmp_path / "view.txt"
    result = run("view", "--out", str(out), stdin="garbage input")
    assert result.returncode == 1
    assert not out.exists()


def test_convert_xd_metadata_failure_leaves_out_untouched(tmp_path, fixtures):
    source = json.loads((fixtures / "sample.ipuz.json").read_text())
    source["title"] = "first\nsecond"
    input_path = tmp_path / "multiline-title.ipuz"
    input_path.write_text(json.dumps(source))
    out = tmp_path / "puzzle.xd"
    out.write_text("sentinel")

    result = run(
        "convert",
        "--from",
        "ipuz",
        "--to",
        "xd",
        str(input_path),
        "--out",
        str(out),
    )

    assert result.returncode == 1
    assert "Title metadata cannot contain a line break" in result.stderr
    assert out.read_text() == "sentinel"


def test_blank_flag(tmp_path):
    out = tmp_path / "blank.txt"
    assert run("view", "--blank", str(NATIVE), "--out", str(out)).returncode == 0
    assert out.read_text() == (GOLDEN / "view_bundled_17_blank.txt").read_text()


def test_per_verb_help():
    result = run("view", "--help")
    assert result.returncode == 0
    assert "--blank" in result.stdout


def test_render_svg_to_stdout():
    result = run("render", "--to", "svg", str(NATIVE))
    assert result.returncode == 0
    assert result.stdout.startswith("<svg")
    assert result.stderr == ""


def test_render_out_written_on_success(tmp_path):
    out = tmp_path / "puzzle.svg"
    result = run("render", "--to", "svg", str(NATIVE), "--out", str(out))
    assert result.returncode == 0
    assert result.stdout == ""
    assert out.read_text() == (GOLDEN / "render_bundled_17_solved.svg").read_text()


def test_render_html_to_stdout():
    result = run("render", "--to", "html", str(NATIVE))
    assert result.returncode == 0
    assert result.stdout.startswith("<!doctype html>")


def test_render_png_refuses_terminal():
    # png/pdf must not spew bytes at a real terminal (§6.3); the guard fires
    # before any raster work, so this holds even without the [raster] extra.
    import os
    import pty

    master, slave = pty.openpty()
    proc = subprocess.run(
        [sys.executable, "-m", "xword.cli", "render", "--to", "png", str(NATIVE)],
        stdin=subprocess.DEVNULL,
        stdout=slave,
        stderr=subprocess.PIPE,
        text=True,
    )
    os.close(slave)
    os.close(master)
    assert proc.returncode == 1
    assert "terminal" in proc.stderr.lower()


def test_render_png_out_writes_binary(tmp_path):
    pytest.importorskip("cairosvg")
    out = tmp_path / "puzzle.png"
    result = run("render", "--to", "png", str(NATIVE), "--out", str(out))
    assert result.returncode == 0
    assert result.stdout == ""
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
