# Mercury compared with SWI-Prolog on the crossword engine (2026)

**Status:** finished spike, 2026-12-25. **Plan:** [mercury-spike.md](../plans/mercury-spike.md).
**Code and raw results:** [experiments/mercury](../../experiments/mercury/README.md).
The spike itself changed nothing in the shipped engine. The bug it found was fixed separately,
on 2026-12-25 ([A-F2](../experiments.md)); the timings here are from before that fix.

## Summary

Mercury is much faster than SWI-Prolog on the `arrange` search. Running the same search and
giving the same answers, it is about **17 times faster when written like the Prolog**, and
about **65 times faster when written for speed**. It also runs in the browser, where a
ned.sh crossword takes 11.5 ms from a cold worker instead of about 98 ms.

On `fill` the gain is only 2 to 8 times when a fill exists. Most of that work is operations on
very large integers, which SWI-Prolog already does in C.

I don't recommend moving the engine to Mercury. For everyday requests the search is already a
small part of the total time, and three cheaper changes came out of the spike
([below](#what-is-worth-doing)). The main one was a bug, now fixed: some ordinary seeded
requests ran for many minutes.

## What was compared

Every version makes the same choices in the same order. For 897 tasks, each one matched the
shipped engine on results, node counts, random draws and a hash of the search path.

| Version | What it is |
|---|---|
| Prolog | the shipped engine on SWI-Prolog 11.1.2 |
| Prolog `-O` | the same, with SWI's flag for compiled arithmetic |
| Prolog + C | `-O`, with three inner loops moved to 176 lines of C |
| Mercury, persistent | backtracking search; the grid is an immutable tree |
| Mercury, copied | the same search; the grid array is copied for each word placed |
| Mercury, trailed | the same search; array changes are undone on backtracking, as SWI does. **The fairest comparison of the two runtimes** |
| Mercury, in place | no backtracking; one packed array with hand-written undo |
| C | the in-place algorithm in C, as a yardstick |

Mercury is 22.01.9, compiled through C (`hlc.gc`). That was about 1.4 times faster than its
default `asm_fast.gc` back end.

## `arrange` results

CPU time on 33 tasks, five interleaved rounds. "Times faster" is the geometric mean.

| Version | Times faster than Prolog | Range over tasks | `long_toc_demo`, 50,000 nodes |
|---|---:|---:|---:|
| Prolog | 1 | | 3,974 ms |
| Prolog `-O` | 1.4 | 1.25-1.6 | 2,703 ms |
| Prolog + C | 5.2 | 2.9-9.7 | 677 ms |
| Mercury, persistent | 8.3 | 4.8-11 | 489 ms |
| Mercury, copied | 13 | 5.6-23 | 359 ms |
| **Mercury, trailed** | **17** | 12-23 | 232 ms |
| **Mercury, in place** | **65** | 53-89 | 53 ms |
| C | 108 | 72-194 | 36 ms |

- **From the runtime: about 17 times.** The structure is the same, so this is typed, compiled
  code against a bytecode interpreter. Integer arithmetic was the largest single cost in the
  Prolog profile (16-20%).
- **From redesigned data: another 3.7 times.** That design updates one array of packed integers
  in place, which doesn't suit Prolog.
- **Mercury is within 1.7 times of C** running the same algorithm (range 1.25 to 2.7).
- Rebuilding SWI-Prolog with profile-guided optimisation gained nothing.

Start-up: a Mercury process that solves one request takes 3.8 ms and 7 MiB. The Prolog
equivalent takes about 100 ms and 20 MiB, of which about 80 ms is compiling the engine from
source.

## `fill` results

Same fills and node counts on all eight grids, both with the full ENABLE word list and with a
10,000-word list for which no fill exists. Times are milliseconds, median of 21 runs, for the
search only.

| Grid (full list) | Nodes | Prolog, first run | Prolog | Prolog `-O` | Mercury | Mercury, masks in C |
|---|---:|---:|---:|---:|---:|---:|
| 4×4 | 8 | 1.1 | 1.0 | 0.8 | 0.3 | 0.2 |
| 5×5 | 17 | 6.1 | 6.1 | 4.8 | 3.0 | 1.7 |
| 9×9 | 533 | 160 | 19 | 15 | 2.9 | 2.4 |
| 11×11 | 45 | 9.3 | 9.2 | 7.0 | 1.4 | 1.3 |
| 13×13 | 66 | 19 | 19 | 15 | 3.7 | 3.4 |
| 15×15 | 99 | 22 | 23 | 18 | 3.9 | 3.5 |
| 17×17 | 107 | 411 | 26 | 20 | 3.4 | 3.1 |
| 21×21 | 2,540 | 296 | 275 | 216 | 40 | 36 |

- Against `-O`, Mercury is 1.6 to 6 times faster on these grids. It is 12 to 22 times faster
  at proving that the 10,000-word list has no fill. The masks are much smaller there, so I
  think more of Prolog's time goes on interpretation.
- **Garbage collection hurts both.** In Prolog the word list sits on the stack, and one
  collection has to scan all of it. That is why the first 9×9 and 17×17 runs are so slow, and
  a command-line user only ever sees a first run. In Mercury, collection takes about 40% of
  the time.
- The timing starts after the word list is loaded and indexed.

## In the browser

This worked, though Mercury 22.01.9 has no ready-made route. The build compiles Mercury's
generated C with Emscripten and replaces the garbage collector with a memory block that is
cleared after each request. It matched all 897 tasks under Node, and the browser version
matched Prolog on 200 seeds of the ned.sh request.

| | Shipped bundle | Mercury |
|---|---:|---:|
| New worker to first ned.sh answer, headless Chrome | 98 ms | 11.5 ms |
| Later answers | 10.5 ms | 0.2 ms |
| Download, brotli | about 500 kB, plus 165 kB loaded later | 86 kB |

**This comparison flatters Mercury.** The shipped bundle also validates input, numbers the
grid, builds the full JSON answer and supports every command. The Mercury one returns only
word positions for `arrange`.

## What it cost

- **Code:** about 530 lines for the trailed search and 635 for the in-place one, plus 300
  shared. That covers only the search; input, output, scoring reports and the other commands
  would all need porting.
- **Compiler help:** types, modes and determinism caught most porting mistakes before
  anything ran.
- **Purity:** the node counter, the random generator and the table of layouts already seen
  must survive backtracking, so they need impure code. Two optimisations that reorder goals
  had to be turned off to keep the search order exact.
- **Small ecosystem:** I hit one library bug. In 22.01.9, `bt_array` returns the wrong
  element unless its lower bound is 0. Reported upstream on 2026-12-26 as
  [#158](https://github.com/Mercury-Language/mercury/issues/158), with related bugs in the
  development version as [#157](https://github.com/Mercury-Language/mercury/issues/157).
- **Flexibility:** every change means a rebuild. A running search can be inspected with
  Mercury's debugger, `mdb`, if it was built with debugging on, but it can't be patched as it
  can in SWI-Prolog.

## Bug found in the shipped engine

**Fixed 2026-12-25:** see entry A-F2 in the [experiments log](../experiments.md).

Some ordinary `arrange --strict --seed N` requests ran for many minutes. On the 15×15
40-word and 21×21 80- and 82-word lists, 8 of 72 seeded requests ran past 30 seconds. One
(`ladder_15x15_40w`, seed 10) took 15 minutes and then succeeded.

The cause was `has_legal_order/2` in
[layout_search.pl](../../prolog/crosswordsmith/layout_search.pl). It looked for a legal order
in which to place a finished layout's words, and that search didn't count towards the node
limit. All 8 requests were stuck there. It also dominated some requests that did finish: 9.4
of 9.5 seconds for `ladder_15x15_32w`, seed 7.

A faster language didn't fix it. All 8 also ran past 60 seconds in the fast Mercury version.
A better algorithm did: all 8 now finish in about a second or less. The Mercury versions in
[experiments/mercury](../../experiments/mercury/README.md) still have the old check.

## What is worth doing

1. **Limit the order check. Done** (A-F2): a backwards test settles almost every case, and the
   search behind it now counts towards the node limit.
2. **Ship the command line as a saved state. Done** (`make cli`): small requests went from
   about 100 ms to about 35 ms with identical output. Search speed barely shows at that scale:
   `-O` made no visible difference to the same kind of request.
3. **Consider `-O` for long searches.** It gives 1.4 times for no code. But it also reduces the
   inference count by about a third, so requests that stop at the inference budget would search
   further and could give different answers. Benchmark baselines would need re-recording.
4. **If search speed ever matters, move the inner loops to C first.** That is 5.2 times faster
   for 176 lines and keeps everything else in Prolog. The browser build would need the C linked
   in, which I haven't tried.

A Mercury `arrange` makes sense only for a small, search-only browser bundle. That conflicts
with the "no single consumer" rule in [wasm/README.md](../../wasm/README.md), and ned.sh
visitors already get later crosswords in about 10 ms.

## Limits

- One laptop (Ryzen 7 7730U). Some of the final benchmark ran while I was compiling and testing
  on other cores. Rounds were interleaved, and the median spread between them was 7%.
- The Mercury in-place version was tuned by hand. The Prolog had its own tuning campaigns
  earlier in 2026 and was used as shipped.
- The largest `fill` grid with the 50,000-word list did not finish in Prolog in 120 seconds, so
  that word list isn't in the results.
