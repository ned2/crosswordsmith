"""Private WeasyPrint/font/resource boundary for physical-page composition."""

from __future__ import annotations

import base64
import hashlib
import importlib.resources
import platform
import sys
from dataclasses import dataclass
from typing import Any

from .. import XwordError

FONT_SHA256 = "b4c632e3cdf9acc7f28758fb5a323c8524d7fc6660d46904d9b6cbe2809c419c"
_MISSING_EXTRA = (
    "PDF printing needs the optional print extra. Install it with "
    "`pip install 'xword[print]'` (or run via `uv run --extra print xword …`)."
)
_MISSING_NATIVE = (
    "the print extra is installed but required Pango/HarfBuzz/Fontconfig libraries "
    "could not be loaded. On Debian/Ubuntu install "
    "`libpango-1.0-0 libpangoft2-1.0-0 libharfbuzz-subset0 fontconfig`; "
    "for other supported Linux systems see "
    "https://doc.courtbouillon.org/weasyprint/v69.0/first_steps.html#installation"
)


@dataclass(frozen=True)
class _WeasyPrint:
    HTML: Any
    FontConfiguration: Any
    URLFetcher: Any
    FatalURLFetchingError: Any


def assert_supported_platform() -> None:
    machine = platform.machine().casefold()
    if sys.platform != "linux" or machine not in {"x86_64", "amd64"}:
        raise XwordError("xword print currently supports Linux x86-64 only")


def weasyprint() -> _WeasyPrint:
    """Lazy-load the exact-pinned backend and map its two failure shapes."""
    try:
        from weasyprint import HTML
        from weasyprint.text.fonts import FontConfiguration
        from weasyprint.urls import FatalURLFetchingError, URLFetcher
    except ImportError as exc:
        raise XwordError(_MISSING_EXTRA) from exc
    except OSError as exc:
        raise XwordError(_MISSING_NATIVE) from exc
    return _WeasyPrint(HTML, FontConfiguration, URLFetcher, FatalURLFetchingError)


def font_bytes() -> bytes:
    data = (
        importlib.resources.files("xword.printing.assets")
        .joinpath("DejaVuSans.ttf")
        .read_bytes()
    )
    digest = hashlib.sha256(data).hexdigest()
    if digest != FONT_SHA256:
        raise XwordError(
            "bundled DejaVu Sans font failed its integrity check "
            f"(expected SHA-256 {FONT_SHA256}, got {digest})"
        )
    return data


def font_data_uri() -> str:
    encoded = base64.b64encode(font_bytes()).decode("ascii")
    return f"data:font/ttf;base64,{encoded}"


def locked_fetcher(backend: _WeasyPrint | None = None) -> Any:
    """Return a fetcher accepting exactly the bundled font data resource."""
    backend = backend or weasyprint()
    expected = font_data_uri()

    class BundledFontFetcher(backend.URLFetcher):
        def __init__(self) -> None:
            super().__init__(
                allowed_protocols=("data",), allow_redirects=False, fail_on_errors=True
            )

        def fetch(self, url: str, headers: Any = None) -> Any:
            if url != expected:
                raise backend.FatalURLFetchingError(
                    "xword print rejected an unrecognised resource"
                )
            return super().fetch(url, headers)

    return BundledFontFetcher()


def deterministic_metadata(_document: Any, pdf: Any) -> None:
    """WeasyPrint finisher: keep only the normative deterministic Info fields."""
    title = pdf.info.get("Title")
    author = pdf.info.get("Author")
    string_type = type(pdf.info["Producer"])
    pdf.info.clear()
    if title is not None:
        pdf.info["Title"] = title
    if author is not None:
        pdf.info["Author"] = author
    pdf.info["Producer"] = string_type("xword (WeasyPrint 69.0)")


def render_pdf(source: str) -> bytes:
    """Render trusted source, mapping native/resource failures to domain errors."""
    backend = weasyprint()
    try:
        fetcher = locked_fetcher(backend)
        font_config = backend.FontConfiguration()
        document = backend.HTML(
            string=source,
            media_type="print",
            url_fetcher=fetcher,
        ).render(font_config=font_config)
        return document.write_pdf(finisher=deterministic_metadata)
    except backend.FatalURLFetchingError as exc:
        raise XwordError(f"print resource loading failed: {exc}") from None
    except OSError as exc:
        raise XwordError(_MISSING_NATIVE) from exc
