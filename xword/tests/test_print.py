"""Page-oriented PDF composition (spec D15 / §6.6)."""

import hashlib
import importlib.resources
import sys
import builtins
from decimal import Decimal

import pytest

from xword import XwordError
from xword.printing import Orientation, Paper, PrintSection, PrintSpec
from xword.printing import _backend

FONT_SHA256 = "b4c632e3cdf9acc7f28758fb5a323c8524d7fc6660d46904d9b6cbe2809c419c"


def test_print_spec_defaults_are_fixed_and_hashable():
    spec = PrintSpec()

    assert spec == PrintSpec(
        paper=Paper.a4,
        orientation=Orientation.portrait,
        margin_mm=Decimal("12"),
        sections=(PrintSection.worksheet,),
    )
    assert hash(spec) == hash(PrintSpec())


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"margin_mm": Decimal("7.999")}, "between 8 and 25"),
        ({"margin_mm": Decimal("25.001")}, "between 8 and 25"),
        ({"margin_mm": Decimal("12.0000")}, "three fractional digits"),
        ({"margin_mm": Decimal("NaN")}, "finite"),
        ({"sections": ()}, "at least one section"),
        (
            {"sections": (PrintSection.worksheet, PrintSection.worksheet)},
            "duplicate print section: worksheet",
        ),
        ({"paper": "a4"}, "Paper"),
        ({"orientation": "portrait"}, "Orientation"),
        ({"margin_mm": "12"}, "Decimal"),
        ({"sections": [PrintSection.worksheet]}, "tuple"),
    ],
)
def test_print_spec_rejects_invalid_values(kwargs, message):
    with pytest.raises(XwordError, match=message):
        PrintSpec(**kwargs)


def test_print_spec_is_immutable():
    with pytest.raises(AttributeError):
        PrintSpec().margin_mm = Decimal("13")


def test_print_assets_are_packaged_and_font_is_exact():
    assets = importlib.resources.files("xword.printing.assets")
    font = assets.joinpath("DejaVuSans.ttf").read_bytes()
    licence = assets.joinpath("FONT-LICENSE.txt").read_text(encoding="utf-8")

    assert hashlib.sha256(font).hexdigest() == FONT_SHA256
    assert "Upstream-Name: DejaVu fonts" in licence
    assert "Copyright (c) 2003 by Bitstream" in licence


def test_importing_print_interface_does_not_import_backend():
    assert "weasyprint" not in sys.modules


@pytest.mark.parametrize(
    ("system", "machine"),
    [("darwin", "x86_64"), ("linux", "aarch64"), ("win32", "amd64")],
)
def test_print_platform_gate_is_exact(monkeypatch, system, machine):
    monkeypatch.setattr(_backend.sys, "platform", system)
    monkeypatch.setattr(_backend.platform, "machine", lambda: machine)

    with pytest.raises(XwordError, match="currently supports Linux x86-64 only"):
        _backend.assert_supported_platform()


def _fake_backend_import(monkeypatch, exc):
    real = builtins.__import__

    def fake(name, *args, **kwargs):
        if name == "weasyprint" or name.startswith("weasyprint."):
            raise exc
        return real(name, *args, **kwargs)

    for name in list(sys.modules):
        if name == "weasyprint" or name.startswith("weasyprint."):
            monkeypatch.delitem(sys.modules, name)
    monkeypatch.setattr(builtins, "__import__", fake)


def test_missing_print_extra_is_actionable(monkeypatch):
    _fake_backend_import(monkeypatch, ImportError("No module named 'weasyprint'"))

    with pytest.raises(XwordError, match=r"xword\[print\]"):
        _backend.weasyprint()


def test_missing_print_native_libraries_are_actionable(monkeypatch):
    _fake_backend_import(monkeypatch, OSError("cannot load library 'libpango'"))

    with pytest.raises(XwordError) as excinfo:
        _backend.weasyprint()

    message = str(excinfo.value)
    assert "libpango-1.0-0 libpangoft2-1.0-0" in message
    assert "libharfbuzz-subset0 fontconfig" in message
    assert "doc.courtbouillon.org/weasyprint/v69.0" in message


def test_fetcher_accepts_only_the_exact_bundled_font():
    pytest.importorskip("weasyprint")
    fetcher = _backend.locked_fetcher()
    font_url = _backend.font_data_uri()
    rejected_resource = _backend.weasyprint().FatalURLFetchingError

    fetched = fetcher(font_url)
    assert fetched.headers.get_content_type() == "font/ttf"
    for rejected in (
        "file:///etc/passwd",
        "https://example.invalid/font.ttf",
        "data:text/plain;base64,SGVsbG8=",
        font_url + "x",
    ):
        with pytest.raises(rejected_resource):
            fetcher(rejected)
