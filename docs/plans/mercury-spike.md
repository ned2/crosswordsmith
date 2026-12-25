# Mercury spike: is Mercury faster than SWI-Prolog on our search?

**Status:** done 2026-12-25; see the [findings](../research/mercury-spike-2026.md). Exploratory. Nothing here ships by default.
Reviewed against the code and the Mercury install before starting; the traps that review
found are recorded below.

## Question

Take the search behind `arrange`, run the same search in SWI-Prolog and in Mercury,
and find out how the two compare on speed, memory and start-up, and why.

- **Main goal:** a trustworthy comparison on `arrange`, a real backtracking search.
- **Stretch goal:** the same for the `fill` search, whose cost is mostly large bitmasks.
- **Bonus:** a Mercury program running as WASM.
- **Not a goal:** replacing the engine. If the result argues for that, it gets its own
  plan.

## What is being compared

SWI-Prolog 11.1.2 (the project's native runtime) against Mercury 22.01.9
(`~/src/mercury/current`, C back ends only).

The subject is strict `arrange` from the parsed word list to the chosen layout:

- `search_layout/7` and everything under it in `prolog/crosswordsmith/layout_search.pl`,
  including the blocked-ring step (`close_ring/5`);
- the restart schedule and choice of best layout around it
  (`best_layout/6`, `search_rounds/7`, `layout_reward/4` in `arrange.pl`);
- `all_layouts/3`, the exhaustive enumeration;
- the seeded generator and shuffle (`splitmix64/3`, `seeded_permutation/2` in `core.pl`).

JSON, clue metadata, clue numbering and the CLI stay out. Both sides read the same
plain word list and print the same plain result.

**Why this subject.** It is ordinary logic programming: backtracking, unification, small
structures, state restored on failure. It limits work by nodes, not by SWI inferences, so
another implementation can follow exactly the same path. ned.sh uses it too.

## Correctness comes first

No timing counts until the port does the same work.

**Node counts alone are not enough.** A search that hits its limit reports exactly the
limit whatever path it took, and returns no layout. So both sides also compute a **path
digest**, a running hash of:

- the ordered word IDs in Ones and in Twos at each `place_all` node;
- word ID, start and direction at each placement, including loose ones (`put_loosely`);
- the final state of the random generator.

For each search call both sides must agree on the result, node count, digest and
placements in order; for a whole request, also on the reward and the chosen layout. On the
Prolog side the digest is added from outside with `library(prolog_wrap)`, so the engine is
not edited. Digest runs are separate from timed runs.

**Coverage.** The benchmark fixtures never complete a layout through the blocked-ring step.
Only small, tightly packed lists do. So the check also uses:

- the lists in `tests/layout_search.plt`, whose counts came from an independent brute-force
  program. (Correction: this said `all_layouts/3` gives exactly half those counts, because
  they include transposed layouts. They also count every position in the grid, so half is
  right only when a layout fills the grid.);
- a batch of random lists, many of them short words over a small alphabet.

The inference budget has no Mercury equivalent, so every comparison workload either
finishes well inside it or is limited by nodes.

## Implementations

| ID | What | What it tells us |
|---|---|---|
| **P0** | The shipped Prolog, default flags | The baseline: what users get today |
| **P0-O** | The same code under `swipl -O` | A free speed-up we may be missing. Probes suggest 25-35% less time |
| **P1** | P0 and P0-O on a profile-guided SWI build, if it builds cleanly | The best SWI can do unchanged |
| **M1p** | Mercury, nondeterministic, persistent grid | What a Prolog programmer writes first |
| **M1t** | The same structure with trailed arrays (`.tr` grade) | **The closest match to how SWI works**, so the fairest measure of the runtime |
| **M2** | Mercury, deterministic, unique arrays with explicit undo, packed data | Mercury written for speed |
| **C1** | P0 with its hottest predicates as a C extension | Whether "move the hot loop to C" gets most of the gain |
| **C2** | Optional: the whole search in plain C | How close M2 gets to a practical ceiling |

Quote Mercury ratios against both P0 and P0-O.

**Fairness rules**

- **Same search in every version.** Only the representation may change. If M2 gains from an
  algorithmic or layout idea, try that idea in Prolog too.
- **Same memoisation.** SWI tables `pair_crossings/3` and `answer_letters/2` and drops both
  on each request, which is a large share of short searches. Mercury builds the equivalent
  table per request, inside the timed window. Report SWI with and without the reset.
- **Record grade, flags and C compiler with every number.** Compare `asm_fast` and `hlc`
  forms, and default flags against one tuned build.

## Porting rules

Mercury differs from Prolog in ways that would silently change the search:

- **Order.** By default the compiler may reorder conjunctions and disjunctions. Build with
  `--no-reorder-conj --no-reorder-disj`.
- **Collecting solutions.** `solutions/2` sorts and removes duplicates. Every `findall/3`
  here depends on order, so collect without sorting.
- **Counting.** `count_upto2/2` counts crossings, not distinct placements: a placement
  crossing two words counts twice. Don't remove duplicates first.
- **State that survives backtracking** (node counter, generator, best so far) needs an
  `untrailed` mutable in nondeterministic code. The default is trailed, which in a `.tr`
  grade compiles and quietly undoes the update.
- **Random numbers.** Use `uint64` throughout, including for `mod`. One draw per element,
  even in a one-element list. Order: first words once per request, then Ones, then Twos at
  each node, after the node is counted.
- **Bans** are added going forward and stay in force for later siblings. Carried-forward
  counts may be too high, and that affects order, so reproduce it.
- **Plain arrays** can't pass through nondeterministic code. M2 is therefore deterministic,
  returns the node limit as a result, and enumerates through an accumulator.
- `tr_array.m` is not in the installed library; copy it from the source tree's `extras/`.

## Workloads

1. **Long searches, for speed claims:** `search_layout/7` directly at fixed node limits, on
   `toc_demo` at 15x15, `ladder_21x21_82w`, `spread_11x11_16w`, `ladder_09x09_17w` and
   several random 16-word English lists at 15x15. Each should run for a second or more in
   P0.
2. **Short requests, for latency:** the placed fixtures in `benchmarks/workloads.pl`. These
   take a few to a few hundred ms and never reach the later restart rounds, so they don't
   support general speed claims.
3. **Exhaustive:** `all_layouts/3` on small lists. Good for correctness and decent for
   timing, but their tiny alphabets make them unrepresentative.
4. **ned.sh:** its six navigation words on 13x13 with fixed seeds. This measures set-up more
   than search.

## Measurement

- **Separate three things:** process start-up, search, and whole command. Never quote one
  as another.
- **Search time** is process CPU time taken inside the process after warm-up, with the same
  clock on both sides. Repeat short workloads until a sample is long enough to time.
- **Reset the seed before every repetition.** Generator state otherwise carries over, and
  each repeat runs a different search.
- **Interleave** implementations in rounds, pinned to one core. Report median and spread,
  and record machine load. Other sessions use this machine, so check first.
- **Also record** user-mode instructions and cycles (`perf stat`), because the CPU governor
  makes time noisy; peak memory; garbage-collection share, with default and large initial
  heaps for Mercury; and program size.
- **Time per node only within one workload.** It varies more than tenfold between
  workloads. Count ordinary and blocked-ring nodes separately.
- Lead with per-workload ratios. Any average is a geometric mean with its range.

**Expectations, written down before measuring.** These are guesses, against P0. M1p: 2-6
times faster. M1t: 3-10. M2: 10-40. C1: 2-4. Start-up: Mercury far ahead. `fill`: under 5,
because SWI already does the bitmask work in C.

## Stages

Each stage ends with a commit, and a note in the findings file if it produced a finding.

1. **Oracle and baseline.** Write every workload's expected results and digests to plain
   text files. Time P0 and P0-O.
2. **M1p and M1t.** Port, and match the oracle everywhere.
3. **First comparison.** M1p, M1t, P0, P0-O. Profile both sides and write down what
   dominates each before designing M2.
4. **M2.** Redesign the data, guided by the profile. Match the oracle again. Measure.
5. **Controls.** C1 and P1. C2 if the ceiling is still in question.
6. **Start-up and size.** Trivial program and full search, both runtimes.
7. **WASM attempt.** Use `--pregenerated-dist` C from the `hlc.gc` grade; ordinary `hlc.gc`
   output assumes a 64-bit machine. The bundled Boehm collector scans neither the stack nor
   static data under Emscripten, so a collection could free live data. Run with collection
   off and measure how far memory lasts. In order: a trivial program in Node, its size and
   start-up, then the search. `int` is 32 bits there.
8. **`fill` (stretch).** Smallest faithful slice first: attempt 1 only, which is greedy with
   a 500-node cap, no random numbers and no weight ageing. Six of the benchmark grids finish
   there. Then add restarts. SWI exports ordered buckets, slots and edges. Prebuild the
   letter masks on both sides and time from the restart loop, since `fill_attempt/8`
   otherwise rebuilds them inside the timed window. Compare nodes per attempt and the word in
   each slot. Mercury's `integer` is too slow for masks of up to 28,000 bits, so use arrays
   of `uint64`, and time the mask operations on their own.
9. **Write-up.**

**When to stop.** A stage stops when its question is answered, not when it is polished.
Drop a line of work after two genuinely different attempts fail for the same reason, and
write down the reason. Stages 5 to 8 are independent: failure in one does not block the
others. Follow surprising results even if they are not on this list, but record them as
additions.

## What else to write down

- **What the compiler caught.** Any mode, determinism or type error that exposes a real
  bug or a wrong assumption in the Prolog. Our determinism tags are checked by hand;
  Mercury checks them at compile time. Bugs found are reported, not fixed on this branch.
- **Cost of writing it:** lines of code, compile time, and which parts of Mercury caused
  repeated mistakes. Work from the installed manuals, not from memory.

## Where things go

- Branch `mercury-spike`, in its own worktree. All code under `experiments/mercury/`, with a
  short README holding the commands to build, check and measure.
- Findings: `docs/research/mercury-spike-2026.md`, started at the first result.
- Raw measurements: `experiments/mercury/results/`.
- No changes to `prolog/`, `wasm/`, goldens, baselines or the shared
  `~/src/swipl-devel` and `~/src/mercury` trees. `make test` must stay unaffected.

## Outcome

The findings file must answer:

1. How much faster or slower is Mercury on the same search, and over what range?
2. How much comes from the runtime (M1t) and how much from redesigned data (M2)?
3. How much of that could we get more cheaply: `-O`, a better SWI build, or a little C?
4. What did it cost in code, effort and lost flexibility?
5. Does it run as WASM, and if so how big is it and how fast does it start?
6. Is anything worth doing in crosswordsmith as a result?
