"""Trusted semantic HTML/CSS composition for ``xword print``."""

from __future__ import annotations

import copy
import io
import re
import unicodedata
from decimal import ROUND_FLOOR, Decimal
from html import escape, unescape

from .. import XwordError
from ..board import ACROSS, DOWN, Board, enumeration_from_cells
from ..render.geometry import board_geometry
from ..render.svg import grid_svg
from . import Orientation, Paper, PrintSection, PrintSpec

_FONT_FAMILY = "Xword Bundled DejaVu Sans"
_SCREEN_FONT = "font-family=\"'Helvetica Neue', Arial, sans-serif\""
_SPACE = re.compile(r"[ \t\r\n]+")
_MIN_CELL_MM = Decimal("5.5")
_MAX_CELL_MM = Decimal("9")
_SUPPORTED_RANGES = (
    (0x20, 0x7E),
    (0xA0, 0xFF),
    (0x100, 0x17F),
    (0x180, 0x24F),
    (0x300, 0x36F),
    (0x2000, 0x206F),
    (0x20A0, 0x20CF),
    (0x2100, 0x214F),
    (0x2200, 0x22FF),
    (0x2700, 0x27BF),
)


def _normalise_text(value: str) -> str:
    return _SPACE.sub(" ", value).strip()


def _visible_text(board: Board, spec: PrintSpec) -> list[str]:
    values: list[str] = []
    for key in ("title", "author"):
        value = board.meta.get(key)
        if isinstance(value, str):
            values.append(_normalise_text(value))
    if PrintSection.worksheet in spec.sections:
        for word in board.words:
            if word.clue:
                values.append(_normalise_text(word.clue))
            values.append(word.enumeration or enumeration_from_cells(word.cells))
    include_all_letters = PrintSection.answer_key in spec.sections
    for row in board.grid:
        for cell in row:
            if cell is not None and cell.letter and (include_all_letters or cell.prefilled):
                values.append(cell.letter)
    return values


def _format_codepoints(points: set[int]) -> str:
    return ", ".join(f"U+{point:04X}" for point in sorted(points))


def validate_board(board: Board, spec: PrintSpec) -> None:
    """Validate semantic/layout requirements that do not require the backend."""
    if PrintSection.answer_key in spec.sections and any(
        cell is not None and not cell.letter for row in board.grid for cell in row
    ):
        raise XwordError("answer-key requires a solved board")
    for section in spec.sections:
        if section is PrintSection.worksheet:
            _worksheet_fit(board, spec)
        else:
            _grid_fit(board, spec, combined=False, answer_key=True)

    rejected: set[int] = set()
    for text in _visible_text(board, spec):
        for char in text:
            point = ord(char)
            if char in "\t\r\n":
                continue
            allowed_block = any(start <= point <= end for start, end in _SUPPORTED_RANGES)
            bidi = unicodedata.bidirectional(char)
            category = unicodedata.category(char)
            if not allowed_block or bidi in {"R", "AL", "AN"} or category in {
                "Cc",
                "Cf",
                "Cs",
                "Zl",
                "Zp",
            }:
                rejected.add(point)
    if rejected:
        raise XwordError(f"unsupported print text: {_format_codepoints(rejected)}")


def validate_font_glyphs(board: Board, spec: PrintSpec, font: bytes) -> None:
    """Reject allowed-block scalars missing from the exact bundled font cmap."""
    from fontTools.ttLib import TTFont

    font_file = TTFont(io.BytesIO(font))
    cmap = font_file.getBestCmap() or {}
    missing = {
        ord(char)
        for text in _visible_text(board, spec)
        for char in text
        if char not in "\t\r\n" and ord(char) not in cmap
    }
    if missing:
        raise XwordError(f"bundled font lacks print glyphs: {_format_codepoints(missing)}")

    section_cells: list[Decimal] = []
    if PrintSection.worksheet in spec.sections:
        section_cells.append(_worksheet_fit(board, spec)[1])
    if PrintSection.answer_key in spec.sections:
        section_cells.append(_grid_fit(board, spec, combined=False, answer_key=True)[0])
    if not section_cells:
        return
    smallest_cell = min(section_cells)
    available_points = (smallest_cell - Decimal("1")) * Decimal("72") / Decimal("25.4")
    units_per_em = Decimal(font_file["head"].unitsPerEm)
    metrics = font_file["hmtx"].metrics
    include_all = PrintSection.answer_key in spec.sections
    for row in board.grid:
        for cell in row:
            if (
                cell is None
                or not cell.letter
                or (not include_all and not cell.prefilled)
            ):
                continue
            size_points = Decimal("10") if len(cell.letter) == 1 else Decimal("6")
            advance = sum(metrics[cmap[ord(char)]][0] for char in cell.letter)
            width_points = Decimal(advance) * size_points / units_per_em
            if width_points > available_points:
                kind = "solution glyph" if len(cell.letter) == 1 else "rebus"
                raise XwordError(
                    f"{kind} cannot fit at {size_points} pt in a "
                    f"{_decimal(smallest_cell)} mm cell; try the other orientation or paper size"
                )


def _decimal(value: Decimal, places: int = 4) -> str:
    quantised = value.quantize(Decimal(1).scaleb(-places))
    return format(quantised.normalize(), "f")


def _paper_dimensions(spec: PrintSpec) -> tuple[Decimal, Decimal]:
    if spec.paper is Paper.a4:
        dimensions = (Decimal("210"), Decimal("297"))
    else:
        dimensions = (Decimal("215.9"), Decimal("279.4"))
    return dimensions if spec.orientation is Orientation.portrait else dimensions[::-1]


def _header_height(board: Board, *, answer_key: bool) -> Decimal:
    height = Decimal("8") if answer_key else Decimal("0")
    if isinstance(board.meta.get("title"), str) and board.meta["title"]:
        height += Decimal("8")
    if isinstance(board.meta.get("author"), str) and board.meta["author"]:
        height += Decimal("5")
    return height


def _grid_fit(
    board: Board, spec: PrintSpec, *, combined: bool, answer_key: bool = False
) -> tuple[Decimal, Decimal, Decimal]:
    page_width, page_height = _paper_dimensions(spec)
    printable_width = page_width - 2 * spec.margin_mm
    printable_height = page_height - 2 * spec.margin_mm
    header = _header_height(board, answer_key=answer_key)
    available_height = (
        printable_height * Decimal("0.55") - header - Decimal("4")
        if combined
        else printable_height - header - Decimal("4")
    )
    cell = min(
        _MAX_CELL_MM,
        printable_width / (Decimal(board.width) + Decimal("0.5")),
        available_height / (Decimal(board.height) + Decimal("0.5")),
    ).quantize(Decimal("0.0001"), rounding=ROUND_FLOOR)
    if cell < _MIN_CELL_MM:
        raise XwordError(
            "grid cannot fit at the 5.5 mm cell-size floor; try the other "
            "orientation or paper size"
        )
    width = (Decimal(board.width) + Decimal("0.5")) * cell
    height = (Decimal(board.height) + Decimal("0.5")) * cell
    return cell, width, height


def _worksheet_fit(board: Board, spec: PrintSpec) -> tuple[bool, Decimal, Decimal, Decimal]:
    try:
        cell, width, height = _grid_fit(board, spec, combined=True)
        return True, cell, width, height
    except XwordError:
        cell, width, height = _grid_fit(board, spec, combined=False)
        return False, cell, width, height


def _grid(board: Board, *, worksheet: bool, cell_mm: Decimal, width: Decimal, height: Decimal) -> str:
    projected = copy.deepcopy(board)
    if worksheet:
        for row in projected.grid:
            for cell in row:
                if cell is not None and not cell.prefilled:
                    cell.letter = None
    svg = grid_svg(board_geometry(projected), css_class="print-grid")
    svg = svg.replace(_SCREEN_FONT, f'font-family="{_FONT_FAMILY}"')
    for old, new in (
        ('fill="#111111"', 'fill="#000000"'),
        ('fill="#333333"', 'fill="#000000"'),
        ('fill="#0066cc"', 'fill="#000000"'),
        ('stroke="#333333"', 'stroke="#000000"'),
        ('stroke="#444444"', 'stroke="#000000"'),
    ):
        svg = svg.replace(old, new)
    ordinary_stroke = _decimal(Decimal("8") / cell_mm)
    bar_stroke = _decimal(Decimal("19.2") / cell_mm)
    svg = svg.replace('stroke-width="1"', f'stroke-width="{ordinary_stroke}"')
    svg = svg.replace('stroke-width="3"', f'stroke-width="{bar_stroke}"')

    number_size = _decimal(Decimal("62.0888889") / cell_mm)
    svg = re.sub(
        r'font-size="9" fill="#000000"',
        f'font-size="{number_size}" fill="#000000"',
        svg,
    )

    def print_letter(match: re.Match[str]) -> str:
        token = unescape(match.group(3))
        points = Decimal("112.888889") if len(token) <= 1 else Decimal("67.733333")
        size = _decimal(points / cell_mm)
        return f'{match.group(1)}font-size="{size}"{match.group(2)}{match.group(3)}</text>'

    svg = re.sub(
        r'(<text [^>]*?)font-size="[0-9]+"([^>]*text-anchor="middle"[^>]*>)(.*?)</text>',
        print_letter,
        svg,
    )
    for r, row in enumerate(board.grid):
        for c, cell in enumerate(row):
            if cell is None or not cell.style:
                continue
            if cell.style.get("color") is not None or cell.style.get("highlight") is True:
                svg = re.sub(
                    rf'(<rect id="cell-r{r}-c{c}"[^>]*?)fill="#[0-9a-fA-F]+"',
                    rf'\1fill="#cccccc"',
                    svg,
                    count=1,
                )
    return (
        f'<div class="grid-frame" style="--cell-mm:{_decimal(cell_mm)};'
        f'--grid-width:{_decimal(width)}mm;--grid-height:{_decimal(height)}mm">'
        f"{svg}</div>"
    )


def _metadata_header(board: Board) -> str:
    parts: list[str] = []
    title = board.meta.get("title")
    author = board.meta.get("author")
    if isinstance(title, str) and title:
        parts.append(f"<h1>{escape(_normalise_text(title))}</h1>")
    if isinstance(author, str) and author:
        parts.append(f'<p class="byline">By {escape(_normalise_text(author))}</p>')
    return "".join(parts)


def _clues(board: Board) -> str:
    parts = ['<main class="clues">']
    for direction, heading in ((ACROSS, "Across"), (DOWN, "Down")):
        words = sorted(
            (word for word in board.words if word.direction == direction),
            key=lambda word: word.number,
        )
        if not words:
            continue
        parts.append(f"<h2>{heading}</h2>")
        for word in words:
            enumeration = word.enumeration or enumeration_from_cells(word.cells)
            clue = _normalise_text(word.clue) if word.clue else ""
            content = f"{escape(clue)} " if clue else ""
            parts.append(
                f'<div class="clue" id="print-word-{word.number}-{direction}">'
                f'<span class="number">{word.number}.</span> '
                f'{content}<span class="enumeration">{escape(enumeration)}</span>'
                "</div>"
            )
    parts.append('<div class="clue-balance-end"></div></main>')
    return "".join(parts)


def _worksheet(board: Board, spec: PrintSpec) -> str:
    combined, cell, width, height = _worksheet_fit(board, spec)
    layout = "combined" if combined else "grid-only"
    return (
        f'<section class="print-section worksheet {layout}">'
        f'<header class="hero">{_metadata_header(board)}'
        f'{_grid(board, worksheet=True, cell_mm=cell, width=width, height=height)}'
        f"</header>{_clues(board)}</section>"
    )


def _answer_key(board: Board, spec: PrintSpec) -> str:
    if any(cell is not None and not cell.letter for row in board.grid for cell in row):
        raise XwordError("answer-key requires a solved board")
    cell, width, height = _grid_fit(board, spec, combined=False, answer_key=True)
    return (
        '<section class="print-section answer-key"><h2 class="answer-label">Answer key</h2>'
        f'<header class="hero">{_metadata_header(board)}'
        f'{_grid(board, worksheet=False, cell_mm=cell, width=width, height=height)}'
        "</header></section>"
    )


def _style(board: Board, spec: PrintSpec, font_uri: str) -> str:
    columns = 2 if spec.orientation is Orientation.portrait else 3
    paper = "A4" if spec.paper is Paper.a4 else "Letter"
    margin = _decimal(spec.margin_mm, places=3)
    return f"""@font-face {{
  font-family: "{_FONT_FAMILY}";
  src: url("{font_uri}") format("truetype");
  font-weight: 400;
  font-style: normal;
}}
@page {{ size: {paper} {spec.orientation.value}; margin: {margin}mm; }}
* {{ box-sizing: border-box; }}
html {{ font-family: "{_FONT_FAMILY}"; font-size: 9pt; line-height: 1.28; color: #000; }}
body {{ margin: 0; }}
.print-section + .print-section {{ break-before: page; }}
h1 {{ font-size: 18pt; font-weight: 400; margin: 0 0 1mm; }}
.byline {{ font-size: 10pt; margin: 0 0 3mm; }}
.answer-label, .clues h2 {{ font-size: 12pt; font-weight: 400; }}
.answer-label {{ margin: 0 0 2mm; }}
.hero {{ break-inside: avoid; margin: 0 0 4mm; }}
.grid-frame {{ width: var(--grid-width); height: var(--grid-height); }}
.print-grid {{ display: block; width: var(--grid-width); height: var(--grid-height); }}
.worksheet.grid-only .clues {{ break-before: page; }}
.clues {{ column-count: {columns}; column-gap: 6mm; column-fill: auto; }}
.clues h2 {{ margin: 0 0 1.5mm; padding: 0 0 0.8mm; border-bottom: 0.25mm solid #000;
  break-after: avoid; page-break-after: avoid; }}
.clue {{ break-inside: avoid; page-break-inside: avoid; overflow-wrap: anywhere;
  margin: 0 0 1.8mm; padding: 0 0 0 4mm; text-indent: -4mm; }}
.number {{ display: inline-block; min-width: 4mm; }}
.clue-balance-end {{ column-span: all; }}
"""


def html_source(board: Board, spec: PrintSpec, *, font_uri: str) -> str:
    sections = []
    for section in spec.sections:
        if section is PrintSection.worksheet:
            sections.append(_worksheet(board, spec))
        else:
            sections.append(_answer_key(board, spec))
    title = board.meta.get("title")
    author = board.meta.get("author")
    metadata = []
    if isinstance(author, str) and author:
        metadata.append(f'<meta name="author" content="{escape(_normalise_text(author), quote=True)}">')
    html_title = _normalise_text(title) if isinstance(title, str) and title else ""
    return (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        f"<title>{escape(html_title)}</title>{''.join(metadata)}"
        f"<style>{_style(board, spec, font_uri)}</style></head><body>"
        f"{''.join(sections)}</body></html>\n"
    )
