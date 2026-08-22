"""Format-detection ladder (spec §7)."""

import pytest

from xword import XwordError
from xword.detect import detect, detect_bytes


def test_puz_magic_bytes_precede_text_decode(fixtures):
    data = (fixtures / "s8_plain.puz").read_bytes()
    assert data[2:14] == b"ACROSS&DOWN\0"
    assert detect_bytes(data) == "puz"


def test_non_puz_bytes_fall_through_to_text_ladder(fixtures):
    data = (fixtures / "bundled_17.native.json").read_bytes()
    assert detect_bytes(data) == "native"


def test_native(fixtures):
    assert detect((fixtures / "bundled_17.native.json").read_text()) == "native"


def test_ipuz_checked_before_native(fixtures):
    assert detect((fixtures / "bundled_17.ipuz.json").read_text()) == "ipuz"
    assert detect((fixtures / "sample.ipuz.json").read_text()) == "ipuz"


def test_ipuz_signal_is_the_url_value_not_the_version_key():
    # a bare `version` key is NOT the ipuz signal
    with pytest.raises(XwordError):
        detect('{"version": "2.0", "cells": []}')
    assert detect('{"kind": ["http://ipuz.org/crossword#1"]}') == "ipuz"


def test_exolve_markers_indented(fixtures):
    assert detect((fixtures / "bundled_17.exolve").read_text()) == "exolve"
    assert detect("  \t exolve-begin\n") == "exolve"


@pytest.mark.parametrize(
    "marker",
    [
        "<ACROSS PUZZLE>\n",
        "## Metadata\n",
        "## [GRID]\n",
        "  ## clues  \n",
    ],
)
def test_xd_explicit_markers(marker):
    assert detect(marker) == "xd"


def test_xd_marker_precedes_exolve_marker():
    assert detect("## Grid\nexolve-begin\n") == "xd"


@pytest.mark.parametrize(
    "text",
    [
        '{"grid": []}',
        "Title: looks metadata-ish\n\nCAT\n\nA1. clue ~ CAT\n",
        "plain text with A1. clue ~ ANSWER inline",
    ],
)
def test_xd_detection_does_not_guess_without_a_marker(text):
    with pytest.raises(XwordError):
        detect(text)


def test_invalid_utf8_is_clean_unrecognised_input():
    with pytest.raises(XwordError) as e:
        detect_bytes(b"\xff")
    assert "unrecognised input" in str(e.value)
    assert "UTF-8" in str(e.value)


def test_implicit_xd_probe_does_not_make_detect_impure(fixtures):
    with pytest.raises(XwordError):
        detect((fixtures / "sample_implicit.xd").read_text())


def test_garbage_names_the_ladder():
    with pytest.raises(XwordError) as e:
        detect("hello world")
    message = str(e.value)
    for needle in ("ipuz", "native", "Exolve", ".xd", ".puz", "--from"):
        assert needle in message
