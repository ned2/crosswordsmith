# Which TUI framework for a crossword setter's app?

Researched 2026-12-28. All web sources and repositories were read that day.
**[measured]** marks numbers I took on this machine, **[inference]** marks my own reasoning.

## Recommendation

**Use Textual, pinned to 8.2.8, and run the Prolog engine as a separate process.**

1. It provides nearly everything the app needs: tables, text inputs, panes, mouse clicks relative to a
   widget, async workers, and headless tests. A 77-line mock-up covered the grid, clicks, scrolling,
   a side pane and a cancellable engine process.
2. `xword/` is already Python, with the board model, numbering, enumeration, ipuz/Exolve/`.puz`/`.xd`
   formats and printing done. Any other language has to call it or rewrite it.
3. The developer already knows it.

**The "slowed down" impression is right, and understates it.** The last release was 2026-06-30, and the
only change merged since is a set of docstring typo fixes. Outside pull requests are closed, and one
person does nearly all the work. They say they will keep maintaining it. I still recommend it because
version 8.2.8 already does what this app needs, it is MIT-licensed pure Python, and the app would be
small enough to move.

**Runner-up: Ratatui (Rust).** It wins if either of these matters more than reuse and familiarity:

- **Installation.** Setters who don't program should get one downloadable file.
- **Upkeep.** You want a framework with several active maintainers.

**What would change the recommendation:**

- A Textual bug blocks the app and can't be worked around or patched locally.
- Textual has had no release by about the end of June 2027, a year after the last one.
- The app becomes something to hand to non-programmers, not mainly a tool for the developer.

**To keep a later move cheap [inference]:** keep puzzle state, undo, autosave and the engine client in
plain Python modules that never import Textual.

## Comparison

"People" is authors of non-bot commits in the last 12 months. Commits are non-merge, non-bot, on the
default branch, counted from clones: 2025-12-28 to 2026-12-28, then the year before.

| | Latest release | Commits: last 12 months / year before | Who | Custom cell drawing | Mouse hit-testing | Input, tables, panes | Tests |
|---|---|---|---|---|---|---|---|
| **Textual** (Python) | 8.2.8, 2026-06-30 | 250 / 1178 (**3 since 1 July**) | one person, no company | yes, line by line | built in, per widget | all built in | headless driver, SVG snapshots |
| **Ratatui** (Rust) | 0.30.2, 2026-06-19 | 268 / 240 | 4 listed maintainers, volunteers | yes, best of the group | do it yourself | tables and layout built in; text input is an add-on | in-memory screen, text snapshots |
| **Bubble Tea** (Go) | 2.4.1, 2026-12-16 | 152 / 464 | a company, Charm | strings, or Lip Gloss layers | Lip Gloss v2 layers | Bubbles add-on library | not checked |
| **OpenTUI** (TS, Rust) | 0.9.19, 2026-12-18 | 1260 / 508 (began July 2025) | a company, Anomaly | yes, frame buffer | built in | built in | in-memory rendering |
| **Ink** (JS) | 8.0.0, 2026-10-03 | 268 / 78 | mainly two people | weak, text in boxes | none found | mostly add-ons | not checked |
| **Urwid** (Python) | 5.4.0, 2026-12-17 | 721 / 36 | mainly one person | yes | not checked | not checked | not checked |
| **`tui` pack** (SWI-Prolog) | 0.3.0, 2026-10-28 | about 100, nearly all in October 2026 | one person | yes | built in | basic input and table | scripted fake terminal |

Release dates and commit counts come from each repository's tags and history: [Textual][tx],
[Ratatui][rt], [Bubble Tea][bt], [OpenTUI][ot], [Ink][ink], [Urwid][uw], [tui pack][ptui].

## Is Textual slowing down?

Yes, in two steps.

**The company closed in 2025.** The maintainer [announced in May 2025][tx-future] that Textualize would
wrap up within weeks, that Textual would continue as open source, and that they would keep maintaining it.

**Code work nearly stopped in July 2026.** Non-merge commits per month on `main`:

| 2026 | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| commits | 62 | 19 | 52 | 44 | 60 | 12 | 1 | 0 | 0 | 1 | 0 | 1 |

For scale, most months of 2024 had 160 to 420 commits. The three commits since 1 July are docstring typos, a
note in the bug template, and a policy change.

- **Releases:** 24 tags in the last 12 months against 40 in the year before; none since 30 June.
- **Issues:** 201 opened and 71 closed in the last 12 months; 310 issues and 118 pull requests open
  (GitHub search). One account opened 36 of the 105 issues since July.
- **Pull requests are closed to outsiders.** A [14 December change][tx-policy] says so and blames
  poor-quality agent submissions. Previous contributors may ask for access.
- **Intent to continue.** A [9 October note][tx-note] says: "I have maintained Rich and Textual for many
  years, and I will continue to do so." It warns of waits and offers help with important, blocking bugs.
- **Not abandoned.** The maintainer answered issues on 27 October and 9 November, and opened a
  [fix][tx-6756] on 9 November that is still unmerged. Rich got typing updates in November.
- **Python 3.15:** the mock-up ran on 3.15.2 [measured]. The package lists support only up to 3.14.

I found no statement about why the work stopped or when it will resume.

## Driving SWI-Prolog

### Options

| Option | Start-up | Dictionary stays loaded | Cancel | Progress | If Prolog crashes |
|---|---|---|---|---|---|
| CLI per request | about 50 ms with `make cli`, 145 ms as a script | no (a saved index helps) | kill the process | stderr | UI unaffected |
| Long-lived `swipl`, JSON lines on stdin/stdout | about 130 ms, once | yes | message to the worker thread, or kill | same pipe | UI unaffected, restart |
| MQI with `swiplserver` | about 440 ms, once | yes | built in | needs a second channel | UI unaffected, restart |
| Janus (inside Python) | about 320 ms to import | yes | thread signal | callbacks | **takes the UI down** |
| libswipl from Rust | not measured | yes | thread signal | callbacks | **takes the UI down** |
| WASM build from JS | not measured here | yes | end the worker | worker messages | worker only |

The crash and progress columns are inference from how each option works.

### Measurements

[measured] Taken from a clean export of commit `0059cf5`, with load average between 6 and 20. Treat
them as rough; the same job varied by a factor of two.

| What | Result |
|---|---|
| `swipl -g halt` | 26 ms |
| Small `lint` request, script / precompiled | 145 ms / 49 ms |
| Round trip to a long-lived process | 0.06 ms; 0.09 ms while it was searching |
| MQI round trip, TCP / Unix socket | **42 ms** / 0.36 ms |
| Janus call | 0.009 ms |
| `fill` amer11 with `cwl50.dict`, CLI each time | about 4.2 s |
| The same fill, dictionary already loaded | 1.5 to 1.9 s once warm (first one 4.0 s) |
| Loading all of `cwl50.dict` (252,200 lines) | 9 to 18 s, using 580 MB |
| `fill` under heavier load, text dictionary / saved index | 6.8 s / 3.8 s |
| Cancelling a running fill by thread signal, 32 tries | 0 to 94 ms |
| The same from inside the Textual mock-up, 2 tries | 425 and 686 ms |
| Memory after 8 cancelled fills | grew from 580 MB to 1.3 GB |

The MQI's 42 ms looks like a TCP buffering delay: its Python client [sends the header and body
separately][mqi-src] without turning that off [inference]. `swiplserver` was last published to PyPI in
January 2022, though SWI-Prolog ships its own copy.

### Recommended approach

**Start with one CLI process per request.** Every verb works this way today. Cancelling is a kill, and
a crash can't reach the UI. Use the precompiled CLI, and a saved index for fills where possible
(`--index` does not accept `--seed` or `--shuffle`, and carries no scores).

**Then add a long-lived process for `fill`**, once repeated lock-and-refill makes loading noticeable:

- `browser_dispatch/3` in `browser.pl` already takes a JSON request and returns a JSON reply for
  `arrange`, `lint`, `export` and `fill`. My throwaway server was about 40 lines.
- Its `fill` re-reads the dictionary text on every call, so a warm version needs a new entry point that
  keeps the loaded index. The pieces exist: `load_dict`, `fill_grid` and `fill_attempt`.
- One thread reads requests while another searches, so cancel and status always get through.
- Restart the process when memory grows. The browser SDK already does this with a spare worker.

**Progress needs engine work.** `fill --verbose` reports each search attempt on stderr, but on a hard
15x15 the first two lines came 16 seconds apart [measured]. A count of nodes searched, sent every half
second or so, would be better.

**Skip Janus and the C interface for this app.** Their faster calls save nothing a person would notice,
and they give up crash isolation. The [Janus manual](../reference/swi-manual/packages/janus.md) also
says Ctrl-C handling needs a special "heartbeat" while Prolog runs.

### Bindings for Rust and Go

- **Rust:** [`swipl`][swipl-rs] was last released and last changed on 2024-02-20.
  [`swipl-embed`][swipl-embed] first appeared on 2026-12-20. It builds SWI-Prolog 11.0.2 into the
  program, so users would not install Prolog at all. It has 13 commits and one star, so it is promising
  but unproven.
- **Go:** I found no maintained binding, only a [Pengines web client][pengine] from 2022. Go would use
  a subprocess.

## Drawing the crossword

### Cell sizes

Terminal characters are about twice as tall as wide, so a square cell needs twice as many columns as rows.

| Style | Columns x rows per cell | 15x15 | 23x23 | Clue numbers |
|---|---|---|---|---|
| Half-block thumbnail | 1 x ½ | 15 x 8 | 23 x 12 | none |
| Compact, no borders | 2 x 1 | 30 x 15 | 46 x 23 | none |
| **Boxed (what `xword view` uses)** | 4 x 2 | 61 x 31 | 93 x 47 | superscripts beside the letter |
| Large boxed | 6 x 3 | 91 x 46 | 139 x 70 | on their own row |

**Suggested use [inference]:**

- **Editor:** boxed, scrolling to follow the cursor. A 15x15 leaves about 60 columns for lists on a
  120-column terminal.
- **Small terminals:** compact, with the current clue number in a status line.
- **Choosing a blank grid:** half-block thumbnails. Six 15x15 grids fit side by side in 100 columns, so
  the setter can compare shapes at a glance.

### Details worth copying

- **Superscript numbers work at 4 x 2.** Two digits plus a letter exactly fill the three inner columns.
  They are hard to read in some fonts, so also show the number in the clue pane.
- **Black squares must cover their borders.** In my mock-up they looked like separate floating bricks.
  [hjklue][hjklue] fixes this with half-block and quarter-block characters at the joins.
- **Don't rely on colour alone.** Mark locked cells with underline or a different letter style as well.
- **Highlight the whole slot**, with a stronger colour for the cursor.

### Image protocols

Treat these as an optional extra for a print-quality preview, not for the editor. [Kitty's list][kitty]
of terminals supporting its protocol includes Ghostty, Konsole, WezTerm, Warp and iTerm2. The
[textual-image][tximg] package also handles Sixel, but warns of flicker when scrolling, and lists GNOME
Terminal as unsupported. `xword render` can already produce a PNG to show.

### Mock-up results

[measured]

- **Textual, 77 lines:** clicks landed on the right cell, including when a 23x23 grid was scrolled.
  Drawing the visible grid took 4 to 14 ms. While the engine loaded a dictionary, the longest pause in
  the UI loop was 13 ms.
- **Ratatui, 39 lines, drawing only:** a full 120x40 screen took 0.3 ms. The program was 580 KB and
  built in 23 seconds. Hit-testing took a few lines of arithmetic. It had no input, engine or scrolling.

Textual is slower, but well inside what feels instant for this app.

### Existing crossword TUIs

I found many solvers and only two small editors, so there is no direct model for a setter's app.

| Project | Language and framework | Last commit | Lesson |
|---|---|---|---|
| [crosstheme][crosstheme] | Python, Textual 8 | 2026-10 | Closest match. Switches between 3-row and 2-row cells to fit the terminal; `on_click` divides by cell size |
| [cruciverbal][cruciverbal] | Rust, Ratatui 0.29 | 2026-02 | Fetches and autosaves puzzles; ignores the mouse |
| [hjklue][hjklue] | Rust, Ratatui 0.29 | 2026-01 | 6 x 3 cells and the best black-square joins |
| [crosstui][crosstui] | Rust, Ratatui | 2026-11 | Keeps puzzle logic in a separate library from the UI |
| [xdplayer][xdplayer] | Python, curses | 2026-02 | Fits a 21x21 in 80 x 25; clicks work on grid and clues |
| [cursewords][cursewords] | Python, blessed | 2025-04 | Boxed cells with subscript numbers |
| [cliptic][cliptic] | Ruby, curses | 2026-03 | Cryptic solver; asks the user to enlarge a small terminal |
| [puzterm][puzterm] | Rust, Termion | 2021-12 | Describes itself as incomplete |
| [CrosswordTUI][ctui], [crossword_editor_rs][cers] | C and Rust, ncurses | 2023, 2021 | The only editors found; not studied |

## Installing it

The engine needs SWI-Prolog 11.x, and that is the harder half of the problem for a non-programmer.

| Route to SWI-Prolog | Version seen | Good enough? |
|---|---|---|
| [Windows and macOS installers][swi-dl] | 11.1.2 | yes |
| [Ubuntu PPA][ppa] (`swi-prolog/devel`) | 11.1.2 for 22.04, 24.04 and 26.04 | yes |
| [Homebrew][brew] | 11.0.4 | probably, not tested |
| [Debian][deb] and Ubuntu's own packages | 9.0.4 to 9.2.9 | no |
| [winget][winget] | 9.2.9 | no |
| [conda-forge][conda] | 10.0.0, Linux only | no |

- **Textual:** two steps. Install SWI-Prolog, then run `uv tool install` for the app. `uv`
  [downloads Python itself][uv-py] if it is missing. The app should check the `swipl` version at start
  and say exactly what to install. The engine files must be shipped inside the Python package.
- **Ratatui:** one file for the UI. With `swipl-embed`, possibly one file for everything.
- **OpenTUI:** Bun can build a standalone program, and the repo's WASM engine could remove the need for
  SWI-Prolog. This is the other plausible one-file route [inference, not tried].

## Notes on each candidate

**Ratatui.** A drawing library, not a full framework: you write the event loop, and
[input comes from another library][rt-events]. Text entry comes from add-ons such as
[`ratatui-textarea`][rt-textarea] (0.9.5, 2026-11-28). Its [maintainers file][rt-maint] lists four people,
though one wrote about a third of last year's non-bot commits. Work sped up from October, and the next
version has breaking changes listed. [Donations][rt-oc] are small, about $1,600 a year.

**Bubble Tea.** Healthy, company-backed and past a major rewrite (2.0.0 on 2026-02-24). Version 2.3 added
[images in views][bt-rel]. It means learning Go and leaving `xword/` behind, with no better Prolog link
than a subprocess.

**OpenTUI.** The fastest-moving option, used in production by OpenCode. It has strong mouse, image and
cell-drawing support. Against it: no 1.0 yet, 271 tags in a year, and it needs
[Bun, or Node 26.4 with an experimental flag][ot-run]. Worth another look if the WASM route matters.

**Ink.** Good for command-line output in React style. I found no click support in its readme, which rules
it out for a grid editor.

**The SWI-Prolog `tui` pack.** This surprised me: mouse, Kitty images, background threads, live reload
and scripted tests, all in the engine's own language. Most of it was written in October 2026 by one
person, version 0.3.0 broke existing apps, and wide characters are not handled yet. Sharing a process
with the engine also loses crash isolation. It would be fun for an experiment, but is too young to
depend on. For Scryer Prolog, [teletext][teletext] says it is not for full apps.

**Urwid.** The best fallback that stays in Python. It is very active again, though mostly through one
person, and its site describes [limited Windows support][urwid-site]. I did not try it.

**Dropped quickly:**

- **prompt_toolkit** (3.0.53, 2026-07-26): built for prompts and line editing; 14 commits in the last year.
- **Notcurses** (3.0.18, 2026-12-05): a C library with strong graphics; mostly one person, and too low-level here.
- **libvaxis** (0.6.0, 2026-12-23): active, but needs Zig; the release before it was in November 2024.
- **Brick** (3.1, 2026-11-19): active and well regarded, but needs Haskell; nearly all one person.
- **FTXUI** (7.0.3, 2026-08-06): active, but C++ brings no benefit here.
- **Terminal.Gui** (2.6.0, 2026-11-21): active with many widgets, but needs .NET.

## Open questions

1. **Who is the app for?** Answered 2026-12-28: at first only the developer, as a minimal TUI for trying
   out these features and seeing whether a fuller app is worth building. That favours Textual. If it is
   later meant for setters who don't program, compare Ratatui with `swipl-embed` first.
2. **Slot suggestions.** No engine verb lists the words that fit one slot. Python could match a simple
   pattern itself; ranking by crossings needs new engine work.
3. **Matching words to blank grids.** The spec leaves this out of `grids` v1 (§8.3a), but the planned
   flow depends on it.
4. **Lock-and-refill.** `fill --seeds` pins whole words. Locking single letters is listed as future work.

## Not verified

- How any of this looks in a real terminal. I tested Textual headlessly and viewed one exported image.
- Windows and macOS: nothing was run on either.
- Building anything with `swipl-embed`, or running the WASM engine from a terminal app.
- Typing delay in Textual. The test driver adds its own waits, so I have no honest figure.
- Charm's current finances. The last funding I saw reported was in 2023.

[tx]: https://github.com/Textualize/textual
[rt]: https://github.com/ratatui/ratatui
[bt]: https://github.com/charmbracelet/bubbletea
[ot]: https://github.com/anomalyco/opentui
[ink]: https://github.com/vadimdemedes/ink
[uw]: https://github.com/urwid/urwid
[ptui]: https://github.com/z5h/tui
[tx-future]: https://textual.textualize.io/blog/2025/05/07/the-future-of-textualize/
[tx-policy]: https://github.com/Textualize/textual/commit/f69e7d783f28bea326823a6a8d03ac7c2f4e6a18
[tx-note]: https://github.com/Textualize/textual/commit/5e5b7ef58b8c5572c13a3ff9027d756623661495
[tx-6756]: https://github.com/Textualize/textual/pull/6756
[mqi-src]: https://github.com/SWI-Prolog/packages-mqi/blob/master/python/swiplserver/prologmqi.py
[swipl-rs]: https://github.com/terminusdb-labs/swipl-rs
[swipl-embed]: https://github.com/exlee/swipl-embed
[pengine]: https://github.com/guregu/pengine
[kitty]: https://sw.kovidgoyal.net/kitty/graphics-protocol/
[tximg]: https://pypi.org/project/textual-image/
[crosstheme]: https://github.com/ztaylor/crosstheme
[cruciverbal]: https://github.com/erhant/cruciverbal
[hjklue]: https://github.com/stmorse/hjklue
[crosstui]: https://github.com/MatrixFrog/crossword
[xdplayer]: https://github.com/devottys/xdplayer
[cursewords]: https://github.com/thisisparker/cursewords
[cliptic]: https://github.com/apexatoll/cliptic
[puzterm]: https://github.com/rparrett/puzterm
[ctui]: https://github.com/David-Mahannah/CrosswordTUI
[cers]: https://github.com/JosePedroDias/crossword_editor_rs
[swi-dl]: https://www.swi-prolog.org/download/devel
[ppa]: https://launchpad.net/~swi-prolog/+archive/ubuntu/devel
[brew]: https://formulae.brew.sh/formula/swi-prolog
[deb]: https://packages.debian.org/stable/swi-prolog
[winget]: https://github.com/microsoft/winget-pkgs/tree/master/manifests/s/SWI-Prolog/SWI-Prolog
[conda]: https://anaconda.org/conda-forge/swi-prolog
[uv-py]: https://docs.astral.sh/uv/concepts/python-versions/
[rt-events]: https://ratatui.rs/concepts/event-handling/
[rt-textarea]: https://docs.rs/crate/ratatui-textarea/0.9.5
[rt-maint]: https://github.com/ratatui/ratatui/blob/main/MAINTAINERS.md
[rt-oc]: https://opencollective.com/ratatui
[bt-rel]: https://github.com/charmbracelet/bubbletea/releases
[ot-run]: https://opentui.com/docs/getting-started/runtime-support
[teletext]: https://github.com/aarroyoc/teletext
[urwid-site]: https://urwid.org/
