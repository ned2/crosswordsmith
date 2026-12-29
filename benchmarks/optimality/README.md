# How close `arrange` gets to the best possible layout

An offline yardstick. It uses the CP-SAT solver from OR-Tools to find the highest reward any legal
layout can have, or an upper limit on it. Nothing here ships, and the engine doesn't use it.

## Results

Trial run on 2026-12-27 with the engine at `85df2d3`, OR-Tools 10.0.0rc1, eight threads of a 16-thread
machine. "Seeds" is the best of `--seed 0` to `--seed 299`. The engine confirmed every layout the
solver found, with the same reward. No solve was given a known layout or score to start from, except
the `real_13x13_12w` proof, which asked for 169 or more.

| List | Words | Default | Seeds | Solver's best | Proven limit | Default / limit | Time |
|---|---:|---:|---:|---:|---:|---:|---:|
| ned.sh's words, 13×13 | 6 | 60 | - | **72** | 72 | 83% | 0.2 s |
| `bundled_17_clues` | 6 | 72 | 72 | **72** | 72 | 100% | 0.2 s |
| `ladder_09x09_08w` | 8 | 79 | 91 | **91** | 91 | 87% | 2 s |
| `spread_09x09_10w` | 10 | 103 | - | **103** | 103 | 100% | 0.6 s |
| `ladder_15x15_12w` | 12 | 134 | - | **146** | 146 | 92% | 7 s |
| `real_13x13_12w` | 12 | 144 | 156 | **168** | 168 | 86% | 75 s to find, 58 min to prove |
| `ladder_09x09_16w` | 16 | 170 | 189 | 194 | 207 | 82% | 10 min, stopped |
| `ladder_09x09_17w` | 17 | 182 | 196 | 194 | 221 | 82% | 10 min, stopped |
| `real_15x15_18w` | 18 | 204 | 228 | 216 | 348 | 59% | 10 min, stopped |
| `ladder_15x15_28w` | 28 | 294 | 320 | 319 | 379 | 78% | 10 min, stopped |

Bold means proven best. The machine was swapping during the 17- and 28-word runs and while 168 was
found, so don't rely on those times. Swapping wasn't measured during the 58-minute proof. Layouts worth keeping are in `layouts/`.

The "Default" column is from the engine of that day. Since A-F4 (`docs/experiments.md`) the default gets
91 for `ladder_09x09_08w`, 139 for `ladder_15x15_12w`, 156 for `real_13x13_12w`, 177 for `ladder_09x09_16w`,
203 for `ladder_09x09_17w`, 228 for `real_15x15_18w` and 330 for `ladder_15x15_28w`. `bundled_17_clues`
and `spread_09x09_10w` are unchanged, and ned.sh's words now get 72.

- **Up to 12 words, the answer is exact.** Real words are harder than the generated `ladder` lists,
  because longer words can cross in more ways.
- **At 16-17 words on 9×9, the limits are weak.** Simply capping each word's crossings gives 215 and
  229, so 207 and 221 add little.
- **At 18 real words and at 28 words, the limits are useless.** Capping gives 392 and 379.
- The solver also finds good layouts, but past about 16 words the engine's seeds do as well or better.

## Running it

Work outside the repo, on disk (`/tmp` is a ramdisk on some machines):

```console
$ export OUT=/var/tmp/crosswordsmith-optimality && mkdir -p $OUT
$ uv venv $OUT/venv && uv pip install --python $OUT/venv/bin/python ortools==10.0.0rc1
$ benchmarks/optimality/solve.sh ladder_15x15_12w 15 600
```

If that stalls on a list of about 12 words, prove a limit by cases. This shows that nothing reaches 169:

```console
$ $OUT/venv/bin/python benchmarks/optimality/split.py $OUT/in_real_13x13_12w.json --target 169
```

It fixes which words go down, 2,048 ways for 12 words, and each extra word doubles that. Try
`--sample 48` first to estimate the time.

To compare the default and seeded layouts with the best on many short lists (results in
`docs/experiments.md`, A-O1):

```console
$ cd benchmarks/optimality
$ $OUT/venv/bin/python gap.py draw 9 80 8:13 > $OUT/new8.json
$ $OUT/venv/bin/python gap.py run $OUT/new8.json 1 50 --time 300
```

80 lists of six words take about 15 seconds and of eight words about 4 minutes, six at a time.
`lists/a-f3-six-words.json` has the 80 lists from A-F3.

## The model

`pairs.py` places words relative to the longest one, so it needs no grid cells. Its header gives the
rules. The reward is `word_reward/5` from `arrange.pl`. The 168 was first found by a version
without the extra constraints, which got the limit down to only 271 in ten minutes. Those constraints speed up the proof without
removing any layout: letters that can't form a rectangle, crossings in neighbouring cells, and a limit
on enclosed regions.

`cells.py` states the same rules cell by cell. It is far slower: it
solved the first four lists exactly, but had made no progress on the `real_13x13_12w` limit when
stopped after about five minutes. It was written first and separately, so it works as a second opinion.

## Checks

| Check | Result |
|---|---|
| `validate_pairs.py REPO tests`: all layouts, against `all_layouts/3`, on the 14 lists in `tests/layout_search.plt` | same 83 layouts |
| `validate_pairs.py REPO random 60`: the same on random dense lists of up to 8 words | same 751 layouts |
| `validate_fixed.py REPO 300 IN...`: engine layouts put into the model must be legal with an equal reward | 900 sampled, plus the default layout of all ten lists and a seeded one for seven: no differences |
| `validate_cells.py REPO counts` and `engine`: `cells.py` against the test counts and the engine's rewards | all 14 counts and all 10 rewards match |

A limit is only as good as the model: if a rule were too strict, the limit would be too low. The first
three checks look for that on small lists and samples. They aren't a proof for larger lists. The limits also trust
CP-SAT, which gives no separate certificate for this kind of problem.
