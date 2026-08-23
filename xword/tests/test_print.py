"""Page-oriented PDF composition (spec D15 / §6.6)."""

import hashlib
import importlib.resources
import re
import shutil
import subprocess
import sys
import unicodedata
import builtins
from xml.etree import ElementTree
from io import BytesIO
from importlib.util import find_spec
from decimal import Decimal

import pytest
from pypdf import PdfReader

from xword import XwordError
from xword.board import ACROSS, DOWN, Board, Cell, Word, derive_words
from xword.formats import parse_board
from xword.printing import Orientation, Paper, PrintSection, PrintSpec, print_pdf
from xword.printing import _backend, _document

FONT_SHA256 = "b4c632e3cdf9acc7f28758fb5a323c8524d7fc6660d46904d9b6cbe2809c419c"
SUPPORTED_CORPUS = (
    "Café naïve façade coöperate Ā ƀ e\u0301 — “curly” ‘quotes’ "
    "€ £ ¥ © ® ™ № ∑ ✓ ± × ÷"
)
PRINT_BACKEND = pytest.mark.skipif(
    find_spec("weasyprint") is None,
    reason="PDF structure/visual test requires the xword[print] extra",
)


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


def test_native_library_failure_during_backend_setup_is_actionable(monkeypatch):
    class FatalResourceError(BaseException):
        pass

    class Backend:
        FatalURLFetchingError = FatalResourceError

        @staticmethod
        def FontConfiguration():
            raise OSError("cannot load library 'libharfbuzz-subset.so'")

    monkeypatch.setattr(_backend, "weasyprint", lambda: Backend())
    monkeypatch.setattr(_backend, "locked_fetcher", lambda _backend: object())

    with pytest.raises(XwordError, match="libharfbuzz-subset0 fontconfig"):
        _backend.render_pdf("<html></html>")


@PRINT_BACKEND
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


def _decorated_board(*, solved: bool = True) -> Board:
    grid = [
        [
            Cell(letter="A" if solved else None, bar_right=True, style={"color": "pink"}),
            Cell(letter="B", prefilled=True, circle=True),
        ],
        [Cell(letter="C" if solved else None), Cell(letter="D" if solved else None)],
    ]
    words = derive_words(grid)
    for index, word in enumerate(words, 1):
        word.clue = f"Clue {index}"
    return Board(
        height=2,
        width=2,
        grid=grid,
        words=words,
        meta={"title": "Print Sample", "author": "A. Setter"},
    )


def test_worksheet_source_projects_prefill_and_decorations():
    source = _document.html_source(_decorated_board(), PrintSpec(), font_uri="FONT")

    assert "Print Sample" in source
    assert "By A. Setter" in source
    assert ">A</text>" not in source
    assert ">B</text>" in source
    assert ">C</text>" not in source
    assert ">D</text>" not in source
    assert source.count("<circle ") == 1
    assert source.count("<line ") == 1
    assert re.search(r'id="cell-r0-c0"[^>]*fill="#cccccc"', source)
    assert source.count(">Across</h2>") == 1
    assert source.count(">Down</h2>") == 1
    for word in _decorated_board().words:
        anchor = f'print-word-{word.number}-{word.direction}'
        assert source.count(anchor) == 1


def test_trusted_source_is_byte_golden_and_repeatable(fixtures, golden):
    board = parse_board((fixtures / "sample.ipuz.json").read_bytes(), "ipuz")
    source = _document.html_source(board, PrintSpec(), font_uri="FONT_DATA_URI")

    assert source == (golden / "print" / "worksheet-sample.html").read_text()
    assert source == _document.html_source(board, PrintSpec(), font_uri="FONT_DATA_URI")
    scrubbed = source.replace("http://www.w3.org/2000/svg", "")
    assert "http:" not in scrubbed and "https:" not in scrubbed and "file:" not in scrubbed


def test_answer_key_requires_a_solved_board_before_backend(monkeypatch):
    monkeypatch.setattr(
        _backend,
        "weasyprint",
        lambda: (_ for _ in ()).throw(AssertionError("backend must not load")),
    )
    spec = PrintSpec(sections=(PrintSection.answer_key,))

    with pytest.raises(XwordError, match="answer-key requires a solved board"):
        print_pdf(_decorated_board(solved=False), spec)


@pytest.mark.parametrize(
    ("paper", "orientation", "expected"),
    [
        (Paper.a4, Orientation.portrait, (595.275591, 841.889764)),
        (Paper.a4, Orientation.landscape, (841.889764, 595.275591)),
        (Paper.letter, Orientation.portrait, (612.0, 792.0)),
        (Paper.letter, Orientation.landscape, (792.0, 612.0)),
    ],
)
@PRINT_BACKEND
def test_print_pdf_has_exact_physical_page_boxes(paper, orientation, expected):
    pdf = print_pdf(_decorated_board(), PrintSpec(paper=paper, orientation=orientation))
    reader = PdfReader(BytesIO(pdf))

    assert pdf.startswith(b"%PDF")
    assert reader.pages
    for page in reader.pages:
        box = page.mediabox
        assert abs(float(box.width) - expected[0]) <= 0.001
        assert abs(float(box.height) - expected[1]) <= 0.001


@PRINT_BACKEND
def test_print_pdf_metadata_is_exact_and_deterministic():
    pdf = print_pdf(_decorated_board())
    reader = PdfReader(BytesIO(pdf))

    assert dict(reader.metadata) == {
        "/Title": "Print Sample",
        "/Author": "A. Setter",
        "/Producer": "xword (WeasyPrint 69.0)",
    }
    assert reader.trailer.get("/ID") is None
    assert b"/CreationDate" not in pdf
    assert b"/ModDate" not in pdf
    assert b"/URI" not in pdf
    assert b"/Launch" not in pdf


@PRINT_BACKEND
def test_missing_metadata_is_omitted_without_placeholder():
    board = _decorated_board()
    board.meta.clear()
    pdf = print_pdf(board)
    reader = PdfReader(BytesIO(pdf))
    text = "\n".join(page.extract_text() or "" for page in reader.pages)

    assert dict(reader.metadata) == {"/Producer": "xword (WeasyPrint 69.0)"}
    assert "Untitled" not in text


@PRINT_BACKEND
def test_supported_text_corpus_is_selectable():
    board = _decorated_board()
    board.words[0].clue = SUPPORTED_CORPUS
    pdf = print_pdf(board)
    text = unicodedata.normalize(
        "NFC", "\n".join(page.extract_text() or "" for page in PdfReader(BytesIO(pdf)).pages)
    )
    expected = unicodedata.normalize("NFC", SUPPORTED_CORPUS)

    for character in set(expected.replace(" ", "")):
        assert character in text


def test_clue_whitespace_is_normalised_and_missing_clue_gets_only_enumeration():
    board = _decorated_board()
    board.words[0].clue = "first\tline\nsecond"
    board.words[1].clue = None
    source = _document.html_source(board, PrintSpec(), font_uri="FONT")

    assert "first line second" in source
    assert "first\tline" not in source and "line\nsecond" not in source
    missing = re.search(
        rf'id="print-word-{board.words[1].number}-{board.words[1].direction}"[^>]*>(.*?)</div>',
        source,
    ).group(1)
    assert "(2)" in missing
    assert "None" not in missing


@pytest.mark.parametrize("bad_text", ["emoji \U0001f600", "Hebrew \u05d0", "bidi \u202econtrol"])
def test_unsupported_or_bidi_text_is_actionable_before_backend(monkeypatch, bad_text):
    board = _decorated_board()
    board.words[0].clue = bad_text
    monkeypatch.setattr(
        _backend,
        "weasyprint",
        lambda: (_ for _ in ()).throw(AssertionError("backend must not load")),
    )

    with pytest.raises(XwordError, match=r"U\+[0-9A-F]{4,6}"):
        print_pdf(board)


@PRINT_BACKEND
def test_allowed_block_scalar_missing_from_font_is_actionable():
    board = _decorated_board()
    board.words[0].clue = "Missing combining glyph \u0350"

    with pytest.raises(XwordError, match=r"bundled font lacks.*U\+0350"):
        print_pdf(board)


def _pdf_fonts(reader):
    records = []
    for page in reader.pages:
        resources = page.get("/Resources", {})
        for reference in resources.get("/Font", {}).values():
            font = reference.get_object()
            descendant = (
                font["/DescendantFonts"][0].get_object()
                if font.get("/DescendantFonts")
                else font
            )
            descriptor_ref = descendant.get("/FontDescriptor")
            descriptor = descriptor_ref.get_object() if descriptor_ref else {}
            records.append((str(font.get("/BaseFont", "")), descriptor))
    return records


@PRINT_BACKEND
def test_pdf_uses_only_embedded_subset_font_and_vector_grid():
    reader = PdfReader(BytesIO(print_pdf(_decorated_board())))
    fonts = _pdf_fonts(reader)

    assert fonts
    assert all(re.match(r"^/[A-Z]{6}\+Xword-Bundled-DejaVu-Sans$", name) for name, _ in fonts)
    assert all(any(key in descriptor for key in ("/FontFile", "/FontFile2", "/FontFile3")) for _, descriptor in fonts)
    assert all(
        not any(xobject.get_object().get("/Subtype") == "/Image" for xobject in page.get("/Resources", {}).get("/XObject", {}).values())
        for page in reader.pages
    )
    assert sum(
        operator in {b"m", b"l", b"re", b"c"}
        for page in reader.pages
        for _operands, operator in page.get_contents().operations
    ) >= 4


@PRINT_BACKEND
def test_same_stack_pdf_bytes_repeat_in_process():
    board = _decorated_board()

    assert print_pdf(board) == print_pdf(board)


@PRINT_BACKEND
def test_answer_key_starts_new_page_and_has_solved_grid_without_clues():
    spec = PrintSpec(sections=(PrintSection.worksheet, PrintSection.answer_key))
    reader = PdfReader(BytesIO(print_pdf(_decorated_board(), spec)))
    page_text = [page.extract_text() or "" for page in reader.pages]

    assert len(page_text) >= 2
    answer_text = page_text[-1]
    assert "Answer key" in answer_text
    assert "Print Sample" in answer_text
    assert "By A. Setter" in answer_text
    assert all(letter in answer_text for letter in "ABCD")
    assert "Across" not in answer_text
    assert "Down" not in answer_text
    assert "Clue" not in answer_text


def _flow_board(clues_per_direction: int = 54) -> Board:
    grid = [[Cell(letter="A") for _ in range(15)] for _ in range(15)]
    words = []
    for direction, prefix in ((ACROSS, "A"), (DOWN, "D")):
        for number in range(1, clues_per_direction + 1):
            marker = f"P{prefix}{number:03d}"
            words.append(
                Word(
                    number=number,
                    direction=direction,
                    cells=[(0, 0), (0, 1)],
                    enumeration="(2)",
                    clue=(
                        f"{marker}S A deliberately long clue testing stable wrapping, "
                        "curly punctuation, keep-together behavior, and an "
                        f"unbreakable-token-{number:03d}-abcdefghijklmnop {marker}E"
                    ),
                )
            )
    return Board(15, 15, grid, words, {"title": "Flow Sample", "author": "Self Made"})


@pytest.mark.parametrize(
    ("orientation", "columns"),
    [(Orientation.portrait, 2), (Orientation.landscape, 3)],
)
@PRINT_BACKEND
def test_complete_ordered_multicolumn_clue_flow(tmp_path, orientation, columns):
    board = _flow_board()
    spec = PrintSpec(orientation=orientation)
    source = _document.html_source(board, spec, font_uri="FONT")
    pdf = print_pdf(board, spec)
    reader = PdfReader(BytesIO(pdf))
    text = "\n".join(page.extract_text() or "" for page in reader.pages)
    expected = ["Across"] + [f"PA{i:03d}S" for i in range(1, 55)]
    expected += ["Down"] + [f"PD{i:03d}S" for i in range(1, 55)]

    assert f"column-count: {columns}" in source
    assert len(reader.pages) > 2
    assert text.count("Across") == text.count("Down") == 1
    assert all(text.count(marker) == 1 for marker in expected)
    assert sorted(expected, key=text.index) == expected
    for prefix in ("A", "D"):
        for number in range(1, 55):
            assert text.count(f"P{prefix}{number:03d}E") == 1

    pdftotext = shutil.which("pdftotext")
    if not pdftotext:
        pytest.skip("Poppler pdftotext is required for print clipping inspection")
    pdf_path = tmp_path / f"flow-{orientation.value}.pdf"
    pdf_path.write_bytes(pdf)
    result = subprocess.run(
        [pdftotext, "-bbox", str(pdf_path), "-"],
        check=True,
        capture_output=True,
        text=True,
    )
    root = ElementTree.fromstring(result.stdout)
    locations = {}
    for page_number, page in enumerate(
        (node for node in root.iter() if node.tag.endswith("page")), 1
    ):
        page_width = float(page.attrib["width"])
        page_height = float(page.attrib["height"])
        for word in (node for node in page.iter() if node.tag.endswith("word")):
            bounds = tuple(float(word.attrib[key]) for key in ("xMin", "yMin", "xMax", "yMax"))
            assert bounds[0] >= -0.001 and bounds[1] >= -0.001
            assert bounds[2] <= page_width + 0.001 and bounds[3] <= page_height + 0.001
            if word.text in expected or re.fullmatch(r"P[AD]\d{3}E", word.text or ""):
                assert word.text not in locations
                locations[word.text] = (page_number, bounds[0], bounds[1], page_width)

    assert set(expected) <= locations.keys()
    margin_pt = 12 / 25.4 * 72
    gap_pt = 6 / 25.4 * 72

    def visual_key(marker):
        page, x, y, width = locations[marker]
        column_width = (width - 2 * margin_pt - (columns - 1) * gap_pt) / columns
        column = max(0, min(columns - 1, round((x - margin_pt) / (column_width + gap_pt))))
        return page, column, y

    assert sorted(expected, key=visual_key) == expected
    for prefix in ("A", "D"):
        for number in range(1, 55):
            start = f"P{prefix}{number:03d}S"
            end = f"P{prefix}{number:03d}E"
            assert visual_key(start)[:2] == visual_key(end)[:2]
    clue_starts = [marker for marker in expected if re.fullmatch(r"P[AD]\d{3}S", marker)]
    final_page = max(visual_key(marker)[0] for marker in clue_starts)
    final_counts = [0] * columns
    for marker in clue_starts:
        page, column, _y = visual_key(marker)
        if page == final_page:
            final_counts[column] += 1
    assert max(final_counts) - min(final_counts) <= 1


@PRINT_BACKEND
def test_oversized_clue_continues_and_unbreakable_token_does_not_clip(tmp_path):
    board = _decorated_board()
    board.words = [
        Word(
            number=1,
            direction=ACROSS,
            cells=[(0, 0), (0, 1)],
            enumeration="(2)",
            clue="OVERSIZEDSTART " + ("wrapped words " * 1200) + ("X" * 400) + " OVERSIZEDEND",
        )
    ]
    pdf = print_pdf(board)
    reader = PdfReader(BytesIO(pdf))
    text = "\n".join(page.extract_text() or "" for page in reader.pages)

    assert len(reader.pages) > 1
    assert text.count("OVERSIZEDSTART") == text.count("OVERSIZEDEND") == 1
    assert "padding: 0 0 0 4mm; text-indent: -4mm" in _document.html_source(
        board, PrintSpec(), font_uri="FONT"
    )
    pdftotext = shutil.which("pdftotext")
    if not pdftotext:
        pytest.skip("Poppler pdftotext is required for print clipping inspection")
    pdf_path = tmp_path / "oversized.pdf"
    pdf_path.write_bytes(pdf)
    result = subprocess.run(
        [pdftotext, "-bbox", str(pdf_path), "-"],
        check=True,
        capture_output=True,
        text=True,
    )
    root = ElementTree.fromstring(result.stdout)
    for page in (node for node in root.iter() if node.tag.endswith("page")):
        width, height = float(page.attrib["width"]), float(page.attrib["height"])
        for word in (node for node in page.iter() if node.tag.endswith("word")):
            assert float(word.attrib["xMin"]) >= -0.001
            assert float(word.attrib["yMin"]) >= -0.001
            assert float(word.attrib["xMax"]) <= width + 0.001
            assert float(word.attrib["yMax"]) <= height + 0.001


def _sized_board(rows: int, cols: int) -> Board:
    return Board(rows, cols, [[Cell(letter="A") for _ in range(cols)] for _ in range(rows)])


@pytest.mark.parametrize(
    ("rows", "cols", "orientation"),
    [
        (15, 15, Orientation.portrait),
        (17, 17, Orientation.portrait),
        (21, 21, Orientation.portrait),
        (15, 21, Orientation.landscape),
    ],
)
@PRINT_BACKEND
def test_grid_cell_size_stays_within_legibility_limits(rows, cols, orientation):
    board = _sized_board(rows, cols)
    spec = PrintSpec(orientation=orientation)
    source = _document.html_source(board, spec, font_uri="FONT")
    cell_mm = Decimal(re.search(r"--cell-mm:([0-9.]+)", source).group(1))

    assert Decimal("5.5") <= cell_mm <= Decimal("9")
    assert print_pdf(board, spec).startswith(b"%PDF")


@PRINT_BACKEND
def test_blank_partial_and_solved_inputs_make_the_same_blank_worksheet():
    blank = _sized_board(3, 3)
    partial = _sized_board(3, 3)
    solved = _sized_board(3, 3)
    for row in blank.grid:
        for cell in row:
            cell.letter = None
    for r, row in enumerate(partial.grid):
        for c, cell in enumerate(row):
            cell.letter = "A" if (r, c) == (0, 0) else None

    assert print_pdf(blank) == print_pdf(partial) == print_pdf(solved)


@PRINT_BACKEND
def test_prefilled_letter_survives_worksheet_projection():
    board = _sized_board(3, 3)
    for row in board.grid:
        for cell in row:
            cell.letter = None
    board.grid[1][1].letter = "Q"
    board.grid[1][1].prefilled = True
    text = "\n".join(
        page.extract_text() or "" for page in PdfReader(BytesIO(print_pdf(board))).pages
    )

    assert "Q" in text


def test_worksheet_uses_grid_only_fallback_before_failing():
    source = _document.html_source(_sized_board(30, 10), PrintSpec(), font_uri="FONT")

    assert 'class="print-section worksheet grid-only"' in source
    assert ".worksheet.grid-only .clues { break-before: page; }" in source


def test_grid_that_cannot_fit_at_floor_fails_with_remedy():
    with pytest.raises(XwordError, match="5.5 mm.*orientation or paper"):
        print_pdf(_sized_board(60, 60))


@PRINT_BACKEND
def test_rebus_is_preserved_and_uses_the_six_point_floor():
    board = _decorated_board()
    board.grid[0][1].letter = "PH"
    spec = PrintSpec(sections=(PrintSection.answer_key,))
    pdf = print_pdf(board, spec)
    text = "\n".join(page.extract_text() or "" for page in PdfReader(BytesIO(pdf)).pages)

    assert "PH" in text


@PRINT_BACKEND
def test_rebus_that_cannot_fit_at_six_points_fails_clearly():
    board = _decorated_board()
    board.grid[0][1].letter = "SUPERCALIFRAGILISTICEXPIALIDOCIOUS"
    spec = PrintSpec(sections=(PrintSection.answer_key,))

    with pytest.raises(XwordError, match="rebus.*cannot fit at 6 pt"):
        print_pdf(board, spec)


@pytest.mark.parametrize(
    ("fixture", "fmt", "spec", "snapshot"),
    [
        (
            "sample.ipuz.json",
            "ipuz",
            PrintSpec(sections=(PrintSection.answer_key,)),
            "answer-circle-rebus.png",
        ),
        ("sample_decorated.exolve", "exolve", PrintSpec(), "worksheet-bars.png"),
        ("sample_shaded.ipuz.json", "ipuz", PrintSpec(), "worksheet-shade.png"),
    ],
)
@PRINT_BACKEND
def test_reviewed_visual_snapshots(tmp_path, fixtures, golden, fixture, fmt, spec, snapshot):
    pytest.importorskip("weasyprint")
    pdftoppm = shutil.which("pdftoppm")
    if not pdftoppm:
        pytest.skip("Poppler pdftoppm is required for print visual snapshots")
    from PIL import Image, ImageChops, ImageStat

    board = parse_board((fixtures / fixture).read_bytes(), fmt)
    pdf_path = tmp_path / "snapshot.pdf"
    pdf_path.write_bytes(print_pdf(board, spec))
    actual_prefix = tmp_path / "snapshot"
    subprocess.run(
        [pdftoppm, "-f", "1", "-singlefile", "-png", "-r", "100", str(pdf_path), str(actual_prefix)],
        check=True,
        capture_output=True,
    )
    with Image.open(actual_prefix.with_suffix(".png")) as actual_image:
        actual = actual_image.convert("RGB")
    with Image.open(golden / "print" / snapshot) as expected_image:
        expected = expected_image.convert("RGB")

    assert actual.size == expected.size
    rms = sum(ImageStat.Stat(ImageChops.difference(actual, expected)).rms) / 3
    assert rms <= 8.0
