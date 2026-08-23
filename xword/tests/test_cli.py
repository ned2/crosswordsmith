"""CLI conventions (spec §8), driven via subprocess — calling app() in-process
raises SystemExit even on success (S1)."""

import json
import subprocess
import sys
import builtins
import warnings
from importlib.util import find_spec
from io import BytesIO
from pathlib import Path

import pytest
from pypdf import PdfReader

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = Path(__file__).parent / "golden"
NATIVE = FIXTURES / "bundled_17.native.json"
PRINT_SAMPLE = FIXTURES / "sample.ipuz.json"
PRINT_BACKEND = pytest.mark.skipif(
    find_spec("weasyprint") is None,
    reason="CLI PDF output test requires the xword[print] extra",
)


def run(*args, stdin: str | None = None, cwd: Path | None = None):
    return subprocess.run(
        [sys.executable, "-m", "xword.cli", *args],
        input=stdin,
        capture_output=True,
        text=True,
        cwd=cwd,
    )


def run_bytes(*args, stdin: bytes | None = None, cwd: Path | None = None):
    return subprocess.run(
        [sys.executable, "-m", "xword.cli", *args],
        input=stdin,
        capture_output=True,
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
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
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


def test_print_help_has_exact_surface_without_loading_backend():
    result = run("print", "--help")

    assert result.returncode == 0
    for option in (
        "--from",
        "--paper",
        "--orientation",
        "--margin",
        "--section",
        "--out",
    ):
        assert option in result.stdout
    for forbidden in ("--to", "--blank", "--theme", "--css", "--printer", "--backend"):
        assert forbidden not in result.stdout
    assert "--empty-section" not in result.stdout
    assert " -o " not in result.stdout


@PRINT_BACKEND
def test_print_defaults_to_a4_portrait_worksheet_on_stdout():
    result = run_bytes("print", str(PRINT_SAMPLE))
    reader = PdfReader(BytesIO(result.stdout))

    assert result.returncode == 0
    assert result.stderr == b""
    assert result.stdout.startswith(b"%PDF")
    assert abs(float(reader.pages[0].mediabox.width) - 595.275591) <= 0.001
    assert abs(float(reader.pages[0].mediabox.height) - 841.889764) <= 0.001
    text = "\n".join(page.extract_text() or "" for page in reader.pages)
    assert "Across" in text and "Down" in text
    assert "Answer key" not in text


@PRINT_BACKEND
def test_print_stdin_matches_positional_bytes():
    positional = run_bytes("print", "--from", "ipuz", str(PRINT_SAMPLE))
    piped = run_bytes(
        "print", "--from", "ipuz", stdin=PRINT_SAMPLE.read_bytes()
    )

    assert positional.returncode == piped.returncode == 0
    assert positional.stdout == piped.stdout


@PRINT_BACKEND
def test_print_all_options_and_repeated_section_order_to_out(tmp_path):
    out = tmp_path / "pack.pdf"
    result = run_bytes(
        "print",
        "--from",
        "ipuz",
        "--paper",
        "letter",
        "--orientation",
        "landscape",
        "--margin",
        "20.125",
        "--section",
        "worksheet",
        "--section",
        "answer-key",
        str(PRINT_SAMPLE),
        "--out",
        str(out),
    )
    reader = PdfReader(out)
    page_text = [page.extract_text() or "" for page in reader.pages]

    assert result.returncode == 0
    assert result.stdout == b"" and result.stderr == b""
    assert abs(float(reader.pages[0].mediabox.width) - 792.0) <= 0.001
    assert abs(float(reader.pages[0].mediabox.height) - 612.0) <= 0.001
    assert "Across" in page_text[0]
    assert "Answer key" in page_text[-1]


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        (("--margin", "7.999"), "between 8 and 25"),
        (("--margin", "25.001"), "between 8 and 25"),
        (("--margin", "12.0000"), "three fractional digits"),
        (
            ("--section", "worksheet", "--section", "worksheet"),
            "duplicate print section: worksheet",
        ),
    ],
)
def test_print_validation_failure_leaves_out_untouched(tmp_path, arguments, message):
    out = tmp_path / "sentinel.pdf"
    out.write_bytes(b"sentinel")
    result = run_bytes("print", *arguments, str(PRINT_SAMPLE), "--out", str(out))

    assert result.returncode == 1
    assert result.stdout == b""
    assert message.encode() in result.stderr
    assert out.read_bytes() == b"sentinel"


def test_print_answer_key_failure_does_not_create_out(tmp_path):
    out = tmp_path / "answer.pdf"
    partial = FIXTURES / "sample_decorated.exolve"
    result = run_bytes(
        "print", "--section", "answer-key", str(partial), "--out", str(out)
    )

    assert result.returncode == 1
    assert b"answer-key requires a solved board" in result.stderr
    assert result.stdout == b""
    assert not out.exists()


@PRINT_BACKEND
def test_print_reversed_section_order_is_preserved(tmp_path):
    out = tmp_path / "reverse.pdf"
    result = run_bytes(
        "print",
        "--section",
        "answer-key",
        "--section",
        "worksheet",
        str(PRINT_SAMPLE),
        "--out",
        str(out),
    )
    page_text = [page.extract_text() or "" for page in PdfReader(out).pages]

    assert result.returncode == 0
    assert "Answer key" in page_text[0] and "Across" not in page_text[0]
    assert "Across" in page_text[-1] and "Answer key" not in page_text[-1]


def test_print_refuses_terminal_before_backend_loading():
    import os
    import pty

    master, slave = pty.openpty()
    proc = subprocess.run(
        [sys.executable, "-m", "xword.cli", "print", str(PRINT_SAMPLE)],
        stdin=subprocess.DEVNULL,
        stdout=slave,
        stderr=subprocess.PIPE,
        text=True,
    )
    os.close(slave)
    os.close(master)

    assert proc.returncode == 1
    assert "terminal" in proc.stderr.lower()
    assert "xword[print]" not in proc.stderr


def test_print_unsupported_platform_fails_before_composition(monkeypatch, tmp_path):
    from xword import cli
    from xword.printing import _backend

    monkeypatch.setattr(_backend.sys, "platform", "darwin")
    monkeypatch.setattr(_backend.platform, "machine", lambda: "x86_64")
    monkeypatch.setattr(
        cli,
        "print_pdf",
        lambda *_args: (_ for _ in ()).throw(AssertionError("must not compose")),
    )

    with pytest.raises(cli.XwordError, match="currently supports Linux x86-64 only"):
        cli.print_command(file=PRINT_SAMPLE, out=tmp_path / "never.pdf")


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        (ImportError("No module named 'weasyprint'"), "xword[print]"),
        (OSError("cannot load library 'libpango'"), "libpango-1.0-0"),
    ],
)
def test_print_backend_dependency_failures_are_clean_cli_errors(
    monkeypatch, capsys, tmp_path, failure, message
):
    from xword import cli
    from xword.printing import _backend

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "weasyprint" or name.startswith("weasyprint."):
            raise failure
        return real_import(name, *args, **kwargs)

    for name in list(sys.modules):
        if name == "weasyprint" or name.startswith("weasyprint."):
            monkeypatch.delitem(sys.modules, name)
    monkeypatch.setattr(builtins, "__import__", fake_import)
    out = tmp_path / "never.pdf"
    monkeypatch.setattr(
        sys,
        "argv",
        ["xword", "print", str(PRINT_SAMPLE), "--out", str(out)],
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(SystemExit) as excinfo:
            cli.main()
    assert excinfo.value.code == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert message in captured.err
    assert not out.exists()


@PRINT_BACKEND
def test_print_puz_input_composes_when_both_extras_are_installed(tmp_path, fixtures):
    pytest.importorskip("pypuz")
    out = tmp_path / "puz-answer.pdf"
    result = run_bytes(
        "print",
        "--from",
        "puz",
        "--section",
        "answer-key",
        str(fixtures / "s8_rebus.puz"),
        "--out",
        str(out),
    )
    text = "\n".join(page.extract_text() or "" for page in PdfReader(out).pages)

    assert result.returncode == 0
    assert "Answer key" in text
    assert "HEART" in text


def test_print_puz_missing_puz_extra_stays_distinct(monkeypatch, capsys, tmp_path, fixtures):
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
    out = tmp_path / "never.pdf"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "xword",
            "print",
            "--from",
            "puz",
            str(fixtures / "s8_plain.puz"),
            "--out",
            str(out),
        ],
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(SystemExit) as excinfo:
            cli.main()
    assert excinfo.value.code == 1
    captured = capsys.readouterr()
    assert "pip install 'xword[puz]'" in captured.err
    assert "xword[print]" not in captured.err
    assert not out.exists()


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
