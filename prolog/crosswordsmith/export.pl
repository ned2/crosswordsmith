% export.pl - Flavour-B standard-format interchange (design-spec §8.2). These
% are TRANSFORMATIONS of the canonical layout JSON (what `arrange` emits), not
% new emitters:
%
%   --to ipuz   : ipuz v2 crossword (a JSON object; reachable onward to
%                 .puz/.jpz/PDF via off-the-shelf kotwords, §3).
%   --to exolve : Exolve plain text (git-diffable; round-trips to Exet).
%
% Enumerations are derived from the answer's space/hyphen/apostrophe/period
% separators (§6.2); clue text rides in meta.clue. Nothing is invented
% (AC-EXP-3): a missing clue is empty.
% Zero project dependencies (it only needs JSON + list/pairs utilities).
%
% Exports: export_solve/2 is the CLI seam; export_layout_dict/2 is the
% file-free shape gate (browser.pl's params path); the layout_to_*/2
% transforms and answer_enumeration/2 are deliberate library API. Everything
% else is internal — tests reach internals as crosswordsmith_export:Pred(...).

:- module(crosswordsmith_export,
          [ export_solve/2,
            export_layout_dict/2,
            layout_to_ipuz/2,
            layout_to_exolve/2,
            answer_enumeration/2
          ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
% library(json), NOT the legacy library(http/json) alias — the alias does not
% resolve in the WASM image (C6).
:- use_module(library(json), [json_read_dict/2, json_write_dict/2]).
:- use_module(library(apply), [maplist/2, maplist/3]).
:- use_module(library(lists), [append/2, member/2, nth0/3]).
:- use_module(library(pairs), [group_pairs_by_key/2, pairs_values/2]).
% must_be/2: export_solve/2's unknown-format guard (C17b).
:- use_module(library(error), [must_be/2]).


% --- load + validate a canonical layout --------------------------------------
export_load(File, Dict) :-
    setup_call_cleanup(open(File, read, S), json_read_dict(S, Dict0), close(S)),
    export_layout_dict(Dict0, Dict).

%!  export_layout_dict(+Dict0:dict, -Dict:dict) is det.
%
%   The canonical-layout shape gate: Dict is Dict0 unchanged if it carries
%   the structure the transforms dereference (positive integer gridLength,
%   grid rows that are lists, words[] entries each an object with
%   answer/direction/cells); throws error(export_invalid_layout, _)
%   otherwise. Factored file-free so the browser path validates through the
%   SAME predicate the CLI does (no duplicated validation to drift).

% Depth (C50):
% a cheap SHAPE check on everything the transforms dereference structurally —
% each grid row must be a list and each words[] entry an object carrying
% answer/direction/cells — so gate-passing garbage can no longer surface as a
% mislabelled internal "engine bug" (a non-list grid row made both transforms
% plain-fail into browser.pl's never-plain-fail backstop) or as a degenerate
% success (a schema-less words entry was silently skipped by the clue
% collectors, blessing garbage with an empty ipuz). CONTENT stays the
% transforms' domain: on a malformed cell they still fail by design with no
% partial output (P17) — this is a shape gate, not schema validation.
export_layout_dict(Dict0, Dict) :-
    (   is_dict(Dict0),
        get_dict(gridLength, Dict0, N), integer(N), N > 0,
        get_dict(grid, Dict0, Rows), is_list(Rows),
        maplist(is_list, Rows),
        get_dict(words, Dict0, Ws), is_list(Ws),
        maplist(export_word_shape, Ws)
    ->  Dict = Dict0
    ;   throw(error(export_invalid_layout, _))
    ).

% One canonical words[] entry: an object with the keys the transforms (and the
% enumeration deriver) read. Mirrors lint_word/3's required key set — answer,
% direction, cells — `number` is optional there and likewise unchecked here.
export_word_shape(W) :-
    is_dict(W),
    get_dict(answer, W, _),
    get_dict(direction, W, _),
    get_dict(cells, W, Cells),
    is_list(Cells).

% A grid cell is white iff it is a dict (a filled cell object); anything else
% (JSON null, however the reader represents it) is a black square. This keeps
% the transforms independent of the null representation.
white_cell(Cell) :- is_dict(Cell).

% Match a word's (string) direction against an atom.
word_dir(W, Dir) :-
    get_dict(direction, W, Raw),
    ( atom(Raw) -> A = Raw ; atom_string(A, Raw) ),
    A == Dir.

% Clue text from meta.clue, or "" when absent (no data invented).
word_clue_text(W, Text) :-
    ( get_dict(meta, W, M), is_dict(M), get_dict(clue, M, C) -> Text = C ; Text = "" ).

% Optional top-level anchor fields (json-output-spec §6.5): the layout MAY
% carry a `title` and/or `author` string. "Present" means bound to a string;
% an absent key OR a JSON null (however the reader spells it) both count as
% ABSENT, so nothing is invented at read time. The transforms below decide
% per-format what an absent value means (ipuz: omit; exolve: title falls back
% to the Exet-safe default, author is simply omitted).
layout_string_field(Dict, Key, Value) :-
    get_dict(Key, Dict, Value),
    string(Value).


% --- closed-subset cell styling (P3 native-schema uplift) --------------------

% A canonical white cell MAY carry two optional decoration fields
% (json-output-spec §6.6, additive-optional): `circle: true` and `color`
% (a non-empty CSS colour string). Absent means today's semantics; the
% transforms below are their only readers, and unknown cell keys stay
% ignored exactly as before the uplift - an old layout remains valid.

% Circled iff the `circle` key carries JSON true: json_read_dict decodes
% true/false to the atoms true/false, so any other spelling counts as absent.
cell_circled(Cell) :- get_dict(circle, Cell, true).

% The cell's background shade, iff its `color` key carries a non-empty string.
% An empty string reads as ABSENT (matching the consumer-side shade read), so
% nothing degenerate reaches the emitted formats.
cell_color(Cell, Colour) :-
    get_dict(color, Cell, Colour),
    string(Colour),
    string_length(Colour, L),
    L > 0.

% Guard, called on every white cell BEFORE its decorations are read: a
% PRESENT `color` key must at least carry a string. This makes a malformed
% color fail the transform outright (P17 - no partial output) instead of
% being silently skipped by a decoration collector downstream; emptiness is
% absence (cell_color/2), not malformedness.
cell_styling_valid(Cell) :-
    ( get_dict(color, Cell, Raw) -> string(Raw) ; true ).

% The cell's ipuz StyleSpec, iff it carries at least one decoration; failure
% means "unstyled", the caller's cue to emit the bare number form (keeping
% pre-uplift layouts byte-stable).
ipuz_cell_style(Cell, _{color:Colour, shapebg:"circle"}) :-
    cell_circled(Cell), cell_color(Cell, Colour), !.
ipuz_cell_style(Cell, _{shapebg:"circle"}) :-
    cell_circled(Cell), !.
ipuz_cell_style(Cell, _{color:Colour}) :-
    cell_color(Cell, Colour).


% --- enumeration: derive display runs from the four separators (§6.2) --------

%!  answer_enumeration(+Answer, -Enum:atom) is det.
%
%   Derive the printed enumeration from the answer's space, hyphen,
%   apostrophe, and period separators (§6.2): e.g. "(5,5)", "(4-5)",
%   "(3'1)", or "(2.2)". Answer may be an atom or a string. Authoring typos
%   (leading/trailing/adjacent separators) produce no empty segment (R5); an
%   all-separator answer collapses to "(0)".
answer_enumeration(Answer, Enum) :-
    ( atom(Answer) -> atom_chars(Answer, Chars) ; string_chars(Answer, Chars) ),
    enum_tokens(Chars, 0, Tokens),
    enum_clean(Tokens, Segs),
    ( Segs == [] -> Body = 0 ; atomic_list_concat(Segs, Body) ),
    atomic_list_concat(['(', Body, ')'], Enum).

% Tokenize into letter-run lengths and the separators between them (',' for a
% space, '-' for a hyphen, ''' for an apostrophe, '.' for a period): the
% result is R0, S0, R1, S1, ..., Rk - always run-delimited (runs may be 0 for
% adjacent/leading/trailing separators).
enum_tokens([], N, [N]).
enum_tokens([C|Cs], N, Toks) :-
    ( sep_char(C, S) -> Toks = [N, S | Rest], enum_tokens(Cs, 0, Rest)
    ; N1 is N + 1, enum_tokens(Cs, N1, Toks)
    ).

sep_char(' ', ',').
sep_char('-', '-').
sep_char('''', '''').
sep_char('.', '.').

% Keep only positive runs; a separator is emitted ONLY between two kept runs
% (the one immediately preceding the later run). Leading/trailing/adjacent
% separators and 0-length runs (authoring typos) thus produce no empty segment
% like (2,0) (R5); an all-separator answer collapses to body 0.
enum_clean([R0|Pairs], Clean) :-
    ( R0 > 0 -> Clean = [R0|More], enum_clean_pairs(Pairs, true, More)
    ;          enum_clean_pairs(Pairs, false, Clean) ).

enum_clean_pairs([], _Emitted, []).
enum_clean_pairs([S, R | Rest], Emitted, Out) :-
    ( R > 0
    ->  ( Emitted == true -> Out = [S, R | More] ; Out = [R | More] ),
        enum_clean_pairs(Rest, true, More)
    ;   enum_clean_pairs(Rest, Emitted, Out)
    ).


% --- ipuz v2 -----------------------------------------------------------------

%!  layout_to_ipuz(+Dict:dict, -Ipuz:dict) is semidet.
%
%   Transform a canonical layout dict (export_layout_dict/2-validated) into
%   an ipuz v2 crossword dict: invert null->"#", split the merged cell into
%   parallel puzzle/solution arrays, group words by direction into a clues
%   dict, add version/kind/dimensions. `title`/`author` ride through ONLY
%   when the layout carries them (both optional in ipuz, so kotwords is
%   unaffected either way) - nothing is invented (AC-EXP-3). Styled cells
%   (P3 subset: `circle`/`color`) switch to ipuz's object-form puzzle cell
%   carrying a StyleSpec; unstyled cells keep the plain-number form. The
%   Exet-crash
%   rationale that once forced a default here now lives on the Exolve side
%   (exolve_title_line/2), where the ecosystem requirement actually is.
%   ipuz carries no symmetry field - symmetry stays a crosswordsmith lint
%   concept. On gate-passing malformed CONTENT (e.g. a bad cell) it FAILS by
%   design with no partial output (P17) - the shape gate is not schema
%   validation.
layout_to_ipuz(Dict, Ipuz) :-
    get_dict(gridLength, Dict, N),
    get_dict(grid, Dict, Rows),
    maplist(ipuz_puzzle_row, Rows, Puzzle),
    maplist(ipuz_solution_row, Rows, Solution),
    get_dict(words, Dict, Words),
    ipuz_clues(Words, across, Across),
    ipuz_clues(Words, down, Down),
    % Pass through title/author only when present; put_dict/3 adds the pairs
    % to the base dict (json_write_dict re-sorts all keys, so order is moot).
    findall(K-V, ( member(K, [title, author]), layout_string_field(Dict, K, V) ), Anchors),
    put_dict(Anchors,
        _{ version: "http://ipuz.org/v2",
           kind: ["http://ipuz.org/crossword#1"],
           dimensions: _{width:N, height:N},
           empty: 0,
           puzzle: Puzzle,
           solution: Solution,
           clues: _{'Across':Across, 'Down':Down} },
        Ipuz).

ipuz_puzzle_row(Row, Out) :- maplist(ipuz_puzzle_cell, Row, Out).
ipuz_puzzle_cell(Cell, Out) :-
    ( white_cell(Cell)
    -> cell_styling_valid(Cell),
       ipuz_cell_number(Cell, N),
       ( ipuz_cell_style(Cell, Style) -> Out = _{cell:N, style:Style} ; Out = N )
    ;  Out = '#' ).

ipuz_cell_number(Cell, N) :-
    ( get_dict(number, Cell, Num), integer(Num) -> N = Num ; N = 0 ).

% Invariant: a white cell always carries `letter` and each word carries `answer`
% (the canonical layout contract, structure-checked by export_load/2 up front).
% So the get_dict/3 reads here and in exolve_cell_char / ipuz_clue /
% exolve_clue_line need no fallback; on a malformed cell the transform simply
% fails (no partial ipuz/exolve is emitted) rather than throwing (P17).
ipuz_solution_row(Row, Out) :- maplist(ipuz_solution_cell, Row, Out).
ipuz_solution_cell(Cell, Out) :-
    ( white_cell(Cell) -> get_dict(letter, Cell, Out) ; Out = '#' ).

% Collect one item per word in direction Dir, ordered by clue number. MkItem is
% called as MkItem(W, Num, Item); shared by the ipuz and Exolve clue collectors
% (same findall -> keysort -> pairs_values skeleton, only the per-item goal differs).
:- meta_predicate collect_by_number(+, +, 3, -).
collect_by_number(Words, Dir, MkItem, Items) :-
    findall(Num-Item,
            ( member(W, Words), word_dir(W, Dir), call(MkItem, W, Num, Item) ),
            Pairs),
    keysort(Pairs, Sorted),
    pairs_values(Sorted, Items).

% Clue objects {number, clue, enumeration}, sorted by number.
ipuz_clues(Words, Dir, Clues) :- collect_by_number(Words, Dir, ipuz_clue, Clues).
ipuz_clue(W, Num, _{number:Num, clue:Text, enumeration:Enum}) :-
    get_dict(number, W, Num),
    word_clue_text(W, Text),
    get_dict(answer, W, Answer),
    answer_enumeration(Answer, Enum).


% --- Exolve ------------------------------------------------------------------

%!  layout_to_exolve(+Dict:dict, -Text:atom) is semidet.
%
%   Transform a canonical layout dict (export_layout_dict/2-validated) into
%   Exolve plain text: a grid of letters (white) and '.' (block), then the
%   across/down clue lines (number, clue, enumeration). Exolve numbers the
%   grid itself; our standard numbering matches, so the clue-line numbers
%   align. Styled cells (P3 subset): circled cells gain the '@' grid
%   decorator and shades emit `exolve-colour` directives between the grid
%   and the clues. On gate-passing malformed CONTENT it FAILS by design with
%   no partial output (P17), like layout_to_ipuz/2.
layout_to_exolve(Dict, Text) :-
    get_dict(gridLength, Dict, N),
    get_dict(grid, Dict, Rows),
    get_dict(words, Dict, Words),
    maplist(exolve_grid_row, Rows, GridLines),
    exolve_colour_lines(Dict, ColourLines),
    exolve_clue_lines(Words, across, AcrossLines),
    exolve_clue_lines(Words, down, DownLines),
    format(atom(WLine), "  exolve-width: ~w", [N]),
    format(atom(HLine), "  exolve-height: ~w", [N]),
    exolve_title_line(Dict, TitleLine),
    exolve_setter_lines(Dict, SetterLines),
    % No exolve-id: Exolve documents it as optional and auto-derives it from a
    % content signature, so a constant `crosswordsmith-export` id carried no
    % information and did not preserve solving state across edits (xword-spec
    % ~:242). Head is `exolve-begin`, the title line, then the setter line iff
    % an author is present.
    append([ ['exolve-begin', TitleLine | SetterLines],
             [WLine, HLine, '  exolve-grid:'],
             GridLines,
             ColourLines,
             ['  exolve-across:'], AcrossLines,
             ['  exolve-down:'],   DownLines,
             ['exolve-end'] ],
           AllLines),
    atomic_list_concat(AllLines, '\n', Body),
    atom_concat(Body, '\n', Text).

% exolve-title: the layout's title when present, else an Exet-safe default.
% The default exists ONLY because Exet's Save crashes on a null/absent title
% (its format-agnostic fileTitle() does title.replace(...) — see
% docs/exet-verification.md:144); it is an editable placeholder in any
% downstream tool. This is the one place the engine invents a value, and it is
% a format-ecosystem requirement, not parity-chasing (AC-EXP-2 / xword-spec Q5).
exolve_title_line(Dict, Line) :-
    ( layout_string_field(Dict, title, Title) -> true ; Title = "Untitled" ),
    format(atom(Line), "  exolve-title: ~w", [Title]).

% exolve-setter: the layout's author when present; omitted otherwise (nothing
% invented — the Exet default defends the title alone). Returns a one- or
% zero-element line list so the caller can splice it inline.
exolve_setter_lines(Dict, Lines) :-
    (   layout_string_field(Dict, author, Author)
    ->  format(atom(Line), "  exolve-setter: ~w", [Author]),
        Lines = [Line]
    ;   Lines = []
    ).

% One grid row: letters ('.' for blocks), with '@' decorating circled cells
% (the Exolve circle decorator, matching xword's emitter).
exolve_grid_row(Row, Line) :-
    maplist(exolve_cell_token, Row, Tokens),
    atomic_list_concat(Tokens, Body),
    atom_concat('    ', Body, Line).
exolve_cell_token(Cell, '.') :-
    \+ white_cell(Cell), !.
exolve_cell_token(Cell, Token) :-
    white_cell(Cell),
    cell_styling_valid(Cell),
    get_dict(letter, Cell, L),
    atom_string(L, Letter),
    ( cell_circled(Cell) -> atom_concat(Letter, '@', Token) ; Token = Letter ).

% Background shades become one `exolve-colour:` directive per distinct
% colour, placed between the grid and the clue sections: cells grouped,
% deterministically sorted by (colour, row, col), 1-indexed rNcM specs -
% byte-compatible with xword's Exolve emitter. No shades -> no directives,
% so pre-uplift layouts stay byte-stable. The token pass above has already
% validated any present `color` key (P17) before this pass reads shades.
exolve_colour_lines(Dict, Lines) :-
    get_dict(grid, Dict, Rows),
    findall(Colour-(R-C),
            ( nth0(R, Rows, Row),
              nth0(C, Row, Cell),
              white_cell(Cell),
              cell_color(Cell, Colour) ),
            Shades),
    keysort(Shades, Sorted),
    ( Sorted == [] -> Lines = []
    ; group_pairs_by_key(Sorted, Grouped),
      maplist(exolve_colour_line, Grouped, Lines)
    ).

exolve_colour_line(Colour-RCs, Line) :-
    maplist(exolve_cell_spec, RCs, Specs),
    atomic_list_concat(Specs, ' ', SpecBody),
    format(atom(Line), "  exolve-colour: ~w ~w", [Colour, SpecBody]).

% A 0-based grid index pair -> Exolve's 1-indexed rNcM cell reference.
exolve_cell_spec(R-C, Spec) :-
    R1 is R + 1,
    C1 is C + 1,
    format(atom(Spec), "r~dc~d", [R1, C1]).

exolve_clue_lines(Words, Dir, Lines) :- collect_by_number(Words, Dir, exolve_clue_line, Lines).
exolve_clue_line(W, Num, Line) :-
    get_dict(number, W, Num),
    word_clue_text(W, Clue),
    get_dict(answer, W, Answer),
    answer_enumeration(Answer, Enum),
    format(atom(Line), "    ~w ~w ~w", [Num, Clue, Enum]).


% --- entry point -------------------------------------------------------------

%!  export_solve(+File:atom, +Format:oneof([ipuz,exolve])) is semidet.
%
%   The `export` CLI seam: load + shape-gate the canonical layout File and
%   write the transformed puzzle on the current output (ipuz: a JSON object;
%   exolve: plain text). Throws type_error(oneof([ipuz,exolve]), Format) on
%   an unknown format ATOM (a caller bug, C17b - guarded up-front, so it can
%   never be confused with the data-driven failure below) and
%   error(export_invalid_layout, _) on a malformed layout shape; FAILS (no
%   partial output, P17) if gate-passing malformed CONTENT defeats the
%   transform - that semidet failure is by design, NOT an error case.
export_solve(File, Format) :-
    must_be(oneof([ipuz, exolve]), Format),
    export_solve_(File, Format).

% NB no catch-all clause here: the two clauses also fail BY DESIGN on
% gate-passing malformed content (the no-partial-output policy, P17), so a
% fallback domain_error clause would mislabel that data failure as a caller
% bug. The must_be guard above owns the unknown-format case instead.
export_solve_(File, ipuz) :-
    export_load(File, Dict),
    layout_to_ipuz(Dict, Ipuz),
    current_output(Out),
    json_write_dict(Out, Ipuz),
    nl(Out).
export_solve_(File, exolve) :-
    export_load(File, Dict),
    layout_to_exolve(Dict, Text),
    current_output(Out),
    write(Out, Text).


% --- error messages ----------------------------------------------------------
:- multifile prolog:error_message//1.
prolog:error_message(export_invalid_layout) -->
    [ 'export: input is not a canonical layout (needs gridLength, grid rows, and words each carrying answer/direction/cells)' ].
