"""Parser round-trips (spec §11): identity where lossless, Board-equal otherwise."""

import json

import pytest

from xword import XwordError
from xword.board import ACROSS, DOWN, Board, Cell
from xword.diff import diff_boards
from xword.formats import parse_board, serialize_board


class TestNative:
    def test_round_trip_identity(self, fixtures):
        src = (fixtures / "bundled_17.native.json").read_text()
        out = serialize_board(parse_board(src, "native"), "native")
        assert json.loads(out) == json.loads(src)

    def test_serialize_idempotent(self, fixtures):
        src = (fixtures / "bundled_17.native.json").read_text()
        once = serialize_board(parse_board(src, "native"), "native")
        twice = serialize_board(parse_board(once, "native"), "native")
        assert once == twice

    def test_board_shape(self, fixtures):
        board = parse_board((fixtures / "bundled_17.native.json").read_text())
        assert (board.height, board.width) == (17, 17)
        assert board.meta == {}  # native carries no title/author
        omega = next(w for w in board.words if w.number == 1)
        assert (omega.direction, omega.answer) == (ACROSS, "OMEGA POINT")
        assert omega.enumeration == "(5,5)"  # derived from the answer's space
        assert omega.clue == "Transcending entropy"
        assert "link" in omega.meta  # metadata passthrough kept

    def test_crossing_cell_carries_both_words(self, fixtures):
        board = parse_board((fixtures / "bundled_17.native.json").read_text())
        cell = board.grid[0][3]  # OMEGA POINT x GNOSTIC GOSPELS
        assert (cell.across_num, cell.down_num, cell.number) == (1, 2, 2)

    def test_words_grid_disagreement_is_an_error(self, fixtures):
        obj = json.loads((fixtures / "bundled_17.native.json").read_text())
        obj["words"][0]["cells"] = [[0, 1], [0, 2]]  # not a derived word
        with pytest.raises(XwordError, match="does not match"):
            parse_board(json.dumps(obj), "native")


class TestIpuz:
    def test_round_trip_identity_vs_engine(self, fixtures):
        # our serializer reproduces the engine's ipuz export structurally
        src = (fixtures / "bundled_17.ipuz.json").read_text()
        out = serialize_board(parse_board(src, "ipuz"), "ipuz")
        assert json.loads(out) == json.loads(src)

    def test_engine_int_empty_marker_is_read_not_hardcoded(self, fixtures):
        # the engine declares empty: 0 (int); real-world files use "0" (str)
        board = parse_board((fixtures / "bundled_17.ipuz.json").read_text())
        assert board.grid[1][3].letter == "N"  # non-start white cell, int 0 in puzzle
        assert board.grid[1][0] is None  # "#" block

    def test_numbering_rederived_not_trusted(self, fixtures):
        board = parse_board((fixtures / "bundled_17.ipuz.json").read_text())
        got = {(w.number, w.direction) for w in board.words}
        assert got == {(1, ACROSS), (4, ACROSS), (5, ACROSS), (6, ACROSS), (2, DOWN), (3, DOWN)}

    def test_sample_board_round_trip(self, fixtures):
        src = (fixtures / "sample.ipuz.json").read_text()
        b1 = parse_board(src, "ipuz")
        b2 = parse_board(serialize_board(b1, "ipuz"), "ipuz")
        assert b1 == b2

    def test_sample_encodings(self, fixtures):
        board = parse_board((fixtures / "sample.ipuz.json").read_text())
        assert board.meta == {"title": "Probe Sample", "author": "S4 Spike"}
        assert board.grid[1][0].letter == "PH"  # rebus cell is multi-char
        assert board.grid[0][1].circle  # styled cell object {"cell", "style"}
        assert board.grid[2][2] is None  # str "#" block
        down_words = {w.number: w for w in board.words if w.direction == DOWN}
        assert down_words[1].clue == "First down"  # [number, "text"] clue shape
        assert down_words[1].enumeration == "(3)"  # derived: shape carries no enum
        across = {w.number: w for w in board.words if w.direction == ACROSS}
        assert across[1].enumeration == "(3)"  # object shape: taken from the field

    def test_rebus_blocks_native_serialization(self, fixtures):
        board = parse_board((fixtures / "sample.ipuz.json").read_text())
        # title and the circled cell block first (both structural too, D7);
        # strip them so the assertion pins the rebus check specifically
        board.meta.clear()
        for row in board.grid:
            for cell in row:
                if cell is not None:
                    cell.circle = False
                    cell.style = None
        with pytest.raises(XwordError, match="rebus"):
            serialize_board(board, "native")


class TestExolve:
    def test_board_round_trip(self, fixtures):
        src = (fixtures / "bundled_17.exolve").read_text()
        b1 = parse_board(src, "exolve")
        b2 = parse_board(serialize_board(b1, "exolve"), "exolve")
        assert b1 == b2

    def test_engine_export_parses(self, fixtures):
        board = parse_board((fixtures / "bundled_17.exolve").read_text())
        assert (board.height, board.width) == (17, 17)
        assert board.meta == {"title": "Untitled"}  # in the source, so kept
        omega = next(w for w in board.words if w.number == 1)
        assert omega.clue == "Transcending entropy"
        assert omega.enumeration == "(5,5)"  # parsed back from the clue line
        assert len(omega.cells) == 10

    def test_decorated_sample(self, fixtures):
        board = parse_board((fixtures / "sample_decorated.exolve").read_text())
        assert board.meta == {"title": "Decorated Sample", "author": "S5 Spike"}
        r0 = board.grid[0]
        assert r0[0].bar_right and r0[0].letter == "R"  # R|
        assert r0[1].bar_below  # E_
        assert board.grid[2][1].circle  # 0@
        assert board.grid[2][1].letter is None  # unfilled light = 0
        assert board.grid[1][1] is None  # . block
        assert board.grid[0][0].number == 1  # numbering from geometry, not stored

    def test_decorated_round_trip(self, fixtures):
        src = (fixtures / "sample_decorated.exolve").read_text()
        b1 = parse_board(src, "exolve")
        b2 = parse_board(serialize_board(b1, "exolve"), "exolve")
        assert b1 == b2

    def test_enum_collision_folds_into_clue(self, fixtures):
        # "Beethoven's Fifth (5)" on a 4-cell word: (5) is clue text, enum derived
        board = parse_board((fixtures / "sample_decorated.exolve").read_text())
        d1 = next(w for w in board.words if w.number == 1 and w.direction == DOWN)
        assert d1.clue == "Beethoven's Fifth (5)"
        assert d1.enumeration == "(4)"

    def test_unknown_clue_number_is_an_error(self, fixtures):
        src = (fixtures / "sample_decorated.exolve").read_text()
        with pytest.raises(XwordError, match="no derived word"):
            parse_board(src.replace("2 Adjoin (4)", "9 Adjoin (4)"), "exolve")

    def test_rebus_round_trip(self, fixtures):
        # exolve-option: rebus-cells → space-separated multi-char tokens (Gap 1)
        src = (fixtures / "sample_rebus.exolve").read_text()
        b1 = parse_board(src, "exolve")
        assert b1.grid[0][0].letter == "PH"  # multi-char main
        assert b1.grid[0][0].circle  # decorator on a rebus token (PH@)
        out = serialize_board(b1, "exolve")
        assert "  exolve-option: rebus-cells" in out
        b2 = parse_board(out, "exolve")
        assert b1 == b2


class TestPuz:
    def test_plain_board_mapping(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_plain.puz").read_bytes(), "puz")
        assert (board.height, board.width) == (3, 3)
        assert board.meta == {"title": "S8 Plain", "author": "Crosswordsmith S8"}
        assert board.grid[1][1] is None
        across = [word for word in board.words if word.direction == ACROSS]
        assert [(word.number, word.answer, word.clue) for word in across] == [
            (1, "CAT", "Self-made clue 1"),
            (3, "TEN", "Self-made clue 4"),
        ]

    def test_binary_magic_autodetects(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_plain.puz").read_bytes())
        assert board.meta["title"] == "S8 Plain"

    def test_circle_flags(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_circled.puz").read_bytes(), "puz")
        circles = [
            (row, col)
            for row, cells in enumerate(board.grid)
            for col, cell in enumerate(cells)
            if cell is not None and cell.circle
        ]
        assert circles == [(0, 0), (2, 2)]

    def test_rectangular_grid(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_rectangular.puz").read_bytes(), "puz")
        assert (board.height, board.width) == (3, 4)
        assert len([word for word in board.words if word.direction == DOWN]) == 4

    def test_rebus_token_and_cell_count_enumeration(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_rebus.puz").read_bytes(), "puz")
        assert board.grid[0][0].letter == "HEART"
        across = next(
            word for word in board.words if word.number == 1 and word.direction == ACROSS
        )
        assert across.answer == "HEARTAT"
        assert across.enumeration == "(3)"

    def test_source_metadata_drop_warnings(self, fixtures):
        pytest.importorskip("pypuz")
        board = parse_board((fixtures / "s8_plain.puz").read_bytes(), "puz")
        assert board.parse_warnings == [
            ".puz source field 'copyright' has no Board home; dropped",
            ".puz source field 'notes' has no Board home; dropped",
        ]

    def test_malformed_payload_is_a_domain_error(self):
        pytest.importorskip("pypuz")
        with pytest.raises(XwordError, match=r"invalid \.puz input"):
            parse_board(b"\0\0ACROSS&DOWN\0truncated", "puz")

    def test_malformed_rebus_extension_is_a_domain_error(self, fixtures):
        pytest.importorskip("pypuz")
        from pypuz.file_types import puz

        source = puz.load((fixtures / "s8_rebus.puz").read_bytes())
        source.extensions.pop(puz.Extensions.RebusSolutions)

        with pytest.raises(XwordError, match=r"invalid \.puz input"):
            parse_board(source.tobytes(), "puz")

    def test_missing_clue_is_a_domain_error(self, fixtures):
        pytest.importorskip("pypuz")
        from pypuz.file_types import puz

        source = puz.load((fixtures / "s8_plain.puz").read_bytes())
        source.clues.pop()

        with pytest.raises(XwordError, match=r"invalid \.puz input"):
            parse_board(source.tobytes(), "puz")

    def test_load_time_import_error_uses_missing_extra_message(
        self, monkeypatch, fixtures
    ):
        pytest.importorskip("pypuz")
        from pypuz.file_types import puz

        def missing_dependency(_data):
            raise ImportError("synthetic nested dependency")

        monkeypatch.setattr(puz, "load", missing_dependency)
        with pytest.raises(XwordError, match=r"pip install 'xword\[puz\]'"):
            parse_board((fixtures / "s8_plain.puz").read_bytes(), "puz")

    def test_unsupported_gext_flags_warn_without_losing_circles(self, fixtures):
        pytest.importorskip("pypuz")
        from pypuz.file_types import puz

        source = puz.load((fixtures / "s8_circled.puz").read_bytes())
        markup = source.markup()
        markup.markup[0] |= puz.GridMarkup.Incorrect | puz.GridMarkup.Revealed
        markup.save()

        board = parse_board(source.tobytes(), "puz")

        assert board.grid[0][0].circle
        assert board.grid[2][2].circle
        assert board.parse_warnings[-2:] == [
            ".puz GEXT flag 'incorrect' has no Board home; dropped from 1 cell",
            ".puz GEXT flag 'revealed' has no Board home; dropped from 1 cell",
        ]


class TestXd:
    def test_explicit_sections_and_board_mapping(self, fixtures):
        board = parse_board((fixtures / "sample_explicit.xd").read_text(), "xd")
        assert (board.height, board.width) == (3, 3)
        assert board.meta == {
            "title": "Self-made XD Explicit",
            "author": "Crosswordsmith T3",
        }
        assert board.grid[0][0].letter == "C" and board.grid[0][0].circle
        assert board.grid[0][2].letter == "HEART"
        assert board.grid[1][1] is None
        a1 = next(
            word for word in board.words if word.number == 1 and word.direction == ACROSS
        )
        assert (a1.clue, a1.answer, a1.enumeration) == (
            "First line continued",
            "CAHEART",
            "(3)",
        )
        assert board.parse_warnings == [
            ".xd metadata key 'Editor' has no Board home; dropped",
            ".xd Notes section has no Board home; dropped",
            ".xd clue A1 metadata key 'Refs' has no Board home; dropped",
            ".xd clue markup stripped from 1 clue",
        ]

    def test_implicit_sections_are_last_resort_detection(self, fixtures):
        board = parse_board((fixtures / "sample_implicit.xd").read_text())
        assert board.meta["title"] == "Self-made XD Implicit"
        assert len(board.words) == 6

    @pytest.mark.parametrize(
        "text",
        [
            "hello world",
            "Title: metadata but no grid or clues",
            "CAT\nARE\nTEN",
        ],
    )
    def test_implicit_probe_rejects_arbitrary_text(self, text):
        with pytest.raises(XwordError, match="unrecognised input"):
            parse_board(text)

    def test_explicit_from_xd_always_wins(self, fixtures):
        board = parse_board((fixtures / "sample_implicit.xd").read_text(), "xd")
        assert board.meta["author"] == "Crosswordsmith T3"

    def test_grid_charset_unfilled_underscore_and_shading(self):
        src = (
            "## Metadata\nSpecial: shaded\n\n## Grid\nc._\nA#A\nTEN\n\n"
            "## Clues\nA1. Partial ~ CA\nA3. Bottom ~ TEN\n\n"
            "D1. Left ~ CAT\nD2. Right ~ AN\n"
        )
        board = parse_board(src, "xd")
        assert board.grid[0][0].style == {"color": "gray"}
        assert board.grid[0][1].letter is None
        assert board.grid[0][2] is None and board.grid[1][1] is None

    def test_lowercase_without_special_header_fails(self):
        src = "## Grid\ncat\nARE\nTEN\n\n## Clues\n"
        with pytest.raises(XwordError, match="lowercase.*Special"):
            parse_board(src, "xd")

    def test_rebus_symbol_without_mapping_fails(self):
        src = "## Grid\nC1T\nARE\nTEN\n\n## Clues\n"
        with pytest.raises(XwordError, match="rebus.*Rebus"):
            parse_board(src, "xd")

    @pytest.mark.parametrize("token", ["A", "#", "_", "."])
    def test_reserved_grid_characters_cannot_be_rebus_keys(self, token):
        src = (
            f"## Metadata\nRebus: {token}=HEART\n\n## Grid\nCAT\nARE\nTEN\n\n"
            "## Clues\nA1. Top ~ CAT\nA4. Middle ~ ARE\nA5. Bottom ~ TEN\n\n"
            "D1. Left ~ CAT\nD2. Middle ~ ARE\nD3. Right ~ TEN\n"
        )
        with pytest.raises(XwordError, match="reserved.*rebus grid token"):
            parse_board(src, "xd")

    def test_unknown_explicit_section_is_ignored(self, fixtures):
        src = (fixtures / "sample_explicit.xd").read_text()
        src = src.replace("## Grid", "## Future\nignored extension data\n\n## Grid")
        board = parse_board(src, "xd")
        assert board.meta["title"] == "Self-made XD Explicit"

    def test_grid_row_beginning_with_two_blocks_is_not_a_section_header(self):
        src = (
            "## Metadata\nTitle: Leading blocks\n\n## Grid\n##A\nB#C\nDEF\n\n"
            "## Clues\nA3. Bottom ~ DEF\n\nD1. Right ~ ACF\nD2. Left ~ BD\n"
        )
        board = parse_board(src, "xd")
        assert board.grid[0][0] is None and board.grid[0][1] is None
        assert board.grid[0][2].letter == "A"

    def test_implicit_grid_row_beginning_with_two_blocks_is_not_a_header(self):
        src = (
            "Title: Leading blocks\n\n\n##A\nB#C\nDEF\n\n\n"
            "A3. Bottom ~ DEF\n\nD1. Right ~ ACF\nD2. Left ~ BD\n"
        )
        board = parse_board(src)
        assert board.grid[0][0] is None and board.grid[0][1] is None
        assert board.grid[0][2].letter == "A"

    def test_native_board_with_leading_blocks_round_trips_through_xd(self, fixtures):
        native = parse_board((fixtures / "bundled_17.native.json").read_text(), "native")
        reparsed = parse_board(serialize_board(native, "xd"), "xd")
        assert diff_boards(native, reparsed)["equal"]

    @pytest.mark.parametrize(
        ("clue", "message"),
        [
            ("X1. Unsupported group ~ CAT", "clue group 'X'"),
            ("1. Uniclue ~ CAT", "uniclue"),
        ],
    )
    def test_unsupported_clue_structures_fail(self, clue, message):
        src = f"## Grid\nCAT\nARE\nTEN\n\n## Clues\n{clue}\n"
        with pytest.raises(XwordError, match=message):
            parse_board(src, "xd")

    @pytest.mark.parametrize(
        ("fixture", "golden_name"),
        [
            ("sample_explicit.xd", "convert_sample_explicit.xd"),
            ("sample_implicit.xd", "convert_sample_implicit.xd"),
        ],
    )
    def test_canonical_emit_byte_golden(self, fixtures, golden, fixture, golden_name):
        board = parse_board((fixtures / fixture).read_text(), "xd")
        assert serialize_board(board, "xd") == (golden / golden_name).read_text()

    def test_canonical_emit_is_idempotent(self, fixtures):
        board = parse_board((fixtures / "sample_explicit.xd").read_text(), "xd")
        once = serialize_board(board, "xd")
        twice = serialize_board(parse_board(once, "xd"), "xd")
        assert once == twice

    @pytest.mark.parametrize("key", ["title", "author"])
    @pytest.mark.parametrize("separator", ["\n", "\r"])
    def test_metadata_line_breaks_fail_before_xd_emit(self, fixtures, key, separator):
        board = parse_board((fixtures / "sample_explicit.xd").read_text(), "xd")
        board.meta[key] = f"first{separator}second"
        with pytest.raises(XwordError, match=rf"\.xd {key.title()}.*line break"):
            serialize_board(board, "xd")

    @pytest.mark.parametrize("delimiter", ["/", "*", "_", "-"])
    def test_literal_xd_markup_in_plain_clue_fails_before_emit(
        self, fixtures, delimiter
    ):
        board = parse_board((fixtures / "sample_explicit.xd").read_text(), "xd")
        board.words[0].clue = f"Use {{{delimiter}literal{delimiter}}} syntax"
        with pytest.raises(XwordError, match=r"\.xd cannot encode.*clue markup"):
            serialize_board(board, "xd")

    def test_special_flags_emit_circle_then_shaded(self):
        src = (
            "## Metadata\nSpecial: shaded circle\n\n## Grid\ncAT\nARE\nTEN\n\n"
            "## Clues\nA1. Top ~ CAT\nA4. Middle ~ ARE\nA5. Bottom ~ TEN\n\n"
            "D1. Left ~ CAT\nD2. Middle ~ ARE\nD3. Right ~ TEN\n"
        )
        out = serialize_board(parse_board(src, "xd"), "xd")
        assert "Special: circle shaded\n" in out

    def test_rebus_digits_follow_first_grid_appearance(self):
        src = (
            "## Metadata\nRebus: 7=ALPHA 9=ZED\n\n## Grid\n9A7\nARE\nTEN\n\n"
            "## Clues\nA1. Top ~ ZEDAALPHA\nA4. Middle ~ ARE\nA5. Bottom ~ TEN\n\n"
            "D1. Left ~ ZEDAT\nD2. Middle ~ ARE\nD3. Right ~ ALPHAEN\n"
        )
        out = serialize_board(parse_board(src, "xd"), "xd")
        assert "Rebus: 1=ZED 2=ALPHA\n" in out
        assert "\n1A2\n" in out

    @pytest.mark.parametrize(("count", "supported"), [(8, True), (9, True), (10, False)])
    def test_ordinary_rebus_emit_capacity_is_explicit(self, count, supported):
        board = Board(
            height=1,
            width=count,
            grid=[[Cell(letter=f"R{index}") for index in range(count)]],
            words=[],
        )
        if supported:
            output = serialize_board(board, "xd")
            assert output.count("=") == count
        else:
            with pytest.raises(XwordError, match="at most 9 distinct ordinary rebus"):
                serialize_board(board, "xd")

    def test_special_rebus_uses_lowercase_mapping_and_is_idempotent(self):
        src = (
            "## Metadata\nRebus: q=HEART\nSpecial: circle\n\n## Grid\nqAT\nARE\nTEN\n\n"
            "## Clues\nA1. Top ~ HEARTAT\nA4. Middle ~ ARE\nA5. Bottom ~ TEN\n\n"
            "D1. Left ~ HEARTAT\nD2. Middle ~ ARE\nD3. Right ~ TEN\n"
        )
        once = serialize_board(parse_board(src, "xd"), "xd")
        assert "Rebus: a=HEART\n" in once
        assert "\naAT\n" in once
        assert serialize_board(parse_board(once, "xd"), "xd") == once
