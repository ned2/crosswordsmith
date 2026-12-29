# Building grids around the wanted words

A design for the next spike. Status: designed, probed, then reviewed by a
second agent and corrected on 2026-12-28. The generator is built (`joint.pl`) and is what the TUI
uses since 2026-12-29; see "What was built".

## Recommendation

**Choose whole lines, not single squares.** On the alternating pattern our British grids use, a
15x15 line that holds answers has at most 246 legal black/white patterns, and symmetry leaves only 8
lines to choose. So keep, for each line, the set of patterns still possible. Placing a word
shrinks some sets. A pattern also goes when one of its slots can no longer be any dictionary word.
Place the wanted words first, then pick patterns for the remaining lines, then give the grid to
the existing filler.

A throwaway probe of this was compared with today's pool search, on the README's 20 lists and on 20
new ones it was not tuned on. Lists with a full, filled grid:

| Grid, words wanted | Today, old lists | Probe, old lists | Today, new lists | Probe, new lists |
|---|---|---|---|---|
| 15x15, 5 | 19/20 | 20/20 | 19/20 | 20/20 |
| 15x15, 8 | 6/20 | **20/20** | 8/20 | **20/20** |
| 15x15, 10 | 3/20 | 10/20 | 0/20 | 12/20 |
| 15x15, 12 | 0/20 | 0/20 | not run | not finished |
| 13x13, 5 | 12/20 | **20/20** | 6/20 | **20/20** |
| 13x13, 8 | 0/20 | 4/20 | 2/20 | 7/20 |

On ten themed 8-word lists the reviewer made up, it was 10/10 against 5/10; on six of 10 words, 4/6
against 0/6. Three separately written checkers found no illegal or wrongly filled grid among these.

**Build this alone, and keep the pool only as the thing to beat.** Counting only full, filled grids
and showing the best first, it scores about as well as the pool at 5 words (208 against 220 on the
old lists, 208 against 200 on the new) and gives every 5-word list 18 varied grids.

The main risk has moved. It is no longer whether the words fit, but whether enough of the
grids look good, above all for lists with a 12-letter word, and whether 10 or more words is worth chasing.

## What was built

`joint.pl` is the search, `joint_run.pl` runs it on word lists, `joint_check.py` checks the output without
sharing code with it, and `joint_test.pl` is the soundness test. It differs from the design below in four ways:

- **Looks are hard limits.** At most 26 touching pairs of blacks (since raised to 34), and no solid 2x2. Every touching pair belongs to exactly
  one line's pattern, so the least possible total is known early and hopeless branches are cut.
- **Words are left out by subset.** Half the attempts ask for every word, and the rest leave out
  as few as works. This replaces drop mode, which placed the awkward words first and then dropped the others.
- **Order:** most words held, then least touching, then the rubric.
- **GNOME's template grids are a yardstick**, not only the pool.

At 15x15, 24 s of CPU a list (about 6 s with four workers), British words, grids within both limits, at 26 **[M]**:

| Lists | With a full grid | With 5 or more | Full grids offered, median of 18 |
|---|---|---|---|
| 5 words, 20 fresh | 20 | 20 | 18 |
| 8 words, 20 fresh | 20 | 18 | 15 |
| 8 words, 20 old | 19 (the probe: 12) | 17 | 17.5 |
| 8 words, 10 fresh themed | 9 | 8 | 18 |
| 10 words, 20 fresh | 13 | 8 | 3 |

At 13x13 with a guessed limit of 20 touching pairs, 15 of 20 fresh 5-word lists got a full grid. The probe's 20 of 20 had no such limits.

The checker found nothing wrong in the 1,919 grids of the final runs. It had found 4 with a bad slot count before a fix.
The soundness test kept the right pattern in all 318 replays, half of them with four answers missing from the dictionary.

**The limits against 149 grids that GNOME Crossword Editor offers setters.** Its README does not say where they came
from, so earlier notes are wrong to call them "published". 6 have a solid 2x2, so that ban matches them.
Their median is 24 touching pairs; 97 have at most 26 and 144 at most 34.

**The touching limit is now 34, not 26.** 26 came only from the owner's picks (see "The second sheet"). With 34, on the same
lists, time and checks, 0 of 884 grids wrong **[M]**:

| Lists | Full grid, 26 / 34 | 5 or more, 26 / 34 |
|---|---|---|
| 8 words, 20 fresh | 20 / 20 | 18 / 20 |
| 8 words, 10 fresh themed | 9 / 9 | 8 / 8 |
| 10 words, 20 fresh | 13 / 14 | 8 / 8 |

`layouts_sheet.py` builds `layouts.html`, a blind sheet without letters, and its key, `layouts-key.json`. Neither is in the
repository, because they contain some of GNOME's grids.

**In the TUI.** Each of four workers searches from its own seed for 6 s and sends every grid it finds. The job re-chooses the
best set about once a second and sends the whole set. "More grids" passes the masks already shown, and the new ones must differ
from those by as much as from each other. Results through the server are in `README.md`. Two changes came from testing it there:

- **Long lists:** over 11 words, the search starts by leaving out all but 9 and tries to add one back. Before, it began by
  leaving out one, and found nothing at 15 words or more in 6 s.
- **Accents:** 116 dictionary words kept lower-case accented letters, which reached some finished grids and could not be locked.
  `setup.sh` now folds them.

Must-have words work in `joint.pl` but the server and TUI do not offer them.

## Terms

- **Slot**: a run of white squares that holds one answer.
- **Lattice**: the squares that are always black, every second square of every second row
  (`gridgen.pl`). There are three starting positions.
- **Live line**: a row or column that can hold slots. The others are **dead**: their white squares
  belong only to the slots crossing them.
- **Pattern**: one legal choice of black squares for a whole live line.
- **Full grid**: a grid that holds every wanted word and has been filled.

Numbers marked **[M]** were measured, by the probe or by the reviewer. **[R]** means reasoned, not tested.

## Why this beats searching finished grids

In a finished grid, a slot with four fixed letters is dead 96% of the time. While the black squares
are still open, the line can put one between those letters. For a column with C, T, R and N fixed
in rows 2, 4, 6 and 10 (counting from 0), 202 of its 246 patterns still work **[M]**.

A small example, on row 0 of a 15x15 grid:

1. Place ALLOTTING at columns 0 to 8. Of 246 patterns, 5 remain **[M]**:

   ```
   .........#.....     .........#...##     .........#....#
   .........##....     .........###...
   ```
2. All 5 have a black at column 9, so that square is now known. Column 9 is dead here, so nothing
   else changes. At a live column, the crossing column would drop every pattern that is white there.
3. Row 14 is row 0 turned round, so it now has the same 5 choices, mirrored.
4. Columns 0, 2, 4, 6 and 8 each gain a letter in row 0. Each drops the patterns in which a slot
   covering that square has no word left.

One of the probe's grids, holding ENEMIES, FANNIES, ESPOUSE, HALBERD, TEMPORISES, EDITORIALS,
CHIMES and REMNANTS (capitals). It scores 230; the pool's median is 68 and its best 270.

```
R E M N A N T S # C H I M E S
e # i # b # h # e # u # a # i
c e d i l l a # F A N N I E S
e # t # u # l # f # t # m # e
i n e r t i a # E N E M I E S
p # r # i # m # t # d # n # #
T E M P O R I S E S # a g e d
e # # # n # # # # # g # # # e
d a t e # E D I T O R I A L S
# # i # b # r # o # i # d # c
E S P O U S E # t y m p a n a
t # p # r # a # t # m # m # n
H A L B E R D # i n e x a c t
o # e # a # s # n # s # n # e
s o d i u m # a g i t a t e d
```

## State

**Fixed tables**, one set per size and lattice, built in about 0.05 s **[M]**:

- every legal pattern, as a list of slots. Reuse `gridgen:slot_ok/5` for the length and checking
  rules. Allow at most N//3 blacks in a line. That is a choice about looks, not legality:
  `gridgen.pl` applies it to rows but not to columns, so some legal grids fall outside these tables
  (5 of the 6,000 in the 15x15 pool, 180 of the 3,000 at 13x13 **[M]**);
- for each possible slot (70 at most), a bitmask of the patterns that use it;
- for each position, a bitmask of the patterns that are black there;
- for each pattern, its share of the rubric score (see "Looks").

**Search state**, one compound changed with `setarg/3`, so backtracking restores it:

- `Lines`: one integer per symmetric pair of live lines, with a bit for each pattern still possible.
  A middle line starts with only its symmetric patterns.
- `Words`: for each live line and each possible slot, a bitmask of the dictionary words that still
  match the known letters. A line and its mirror share patterns but not letters.

**Undecided squares are not stored.** A square is black if every remaining pattern is black there,
white if none is, and otherwise undecided. An undecided slot end is the same thing.

**What the dictionary check can soundly say.** Not "this slot is dead", because the slot may never
exist. The sound statement is about a pattern: *it is impossible if any of its slots has no word
left.* A line is dead only when all its patterns are. This never rejects a grid that could be filled,
provided two things hold:

- wanted words missing from the dictionary get their own bit in the masks for their length, so the
  masks are extended for each request. This is the normal case, not a corner: in the reviewer's 18 themed
  lists, 74 of 164 words were missing from the British list, mostly names and phrases **[M]**;
- rejected words are left to the filler, which already handles them.

The reviewer replayed filled pool grids, placing every answer in random orders. Nothing usable was
rejected, apart from grids outside the N//3 limit: 330 of 330 replays passed at 15x15. With four
answers struck from the dictionary, all 327 replays passed with own bits and all 327 failed without **[M]**.

The check is not complete. It ignores clashes between two unplaced answers, and one word used
twice. The filler catches both.

## Search

One attempt:

1. **Pick a lattice**, favouring the one published grids favour (4 in 6, as `gridgen.pl` does).
2. **Pick the wanted word with the fewest places left.** Stop this branch if any word has none.
3. **Sample 12 of its places.** Try each, measure how good the remaining patterns are, and take them
   best first.
4. **Place it**: keep only the patterns with that slot, and pass its letters to the crossing lines.
   Then repeat until nothing changes: any square that became black or white narrows the line crossing it.
5. When all words are in, **complete the lines**, fewest patterns first. Draw each pattern at random,
   weighted by looks and by how many words its slots still allow. Do this 3 to 10 times for each
   placement, because placements are the scarce part.
6. **Check** slot count and connectivity, then `legal/3`, then fill.
7. Restart from an empty grid. Cap the placements tried per attempt: 60 is enough for 8 words, 400
   for 10 **[M]**.

| Rule | Enforced |
|---|---|
| Symmetry, minimum length, half checking, no long unchecked run | by the tables, before any search |
| Slot count | at the end in the probe. In the build, stop once the least or most still possible is out of range **[R]** |
| Connectivity | at the end. It rejected about 1 finished grid in 12 at 8 words; slot count rejected about 1 in 11 **[M]** |

This differs from the first sketch, which alternated words and black squares. Committing to a black
square early gains nothing here: each word already forces the ones it needs, and the rest are better
left open until every word is in.

## Variety

- Restarts give the variety. Neighbouring solutions are near-copies, as `gridgen.pl` found.
- Remove duplicates with `gridgen:canonical/3`, then apply the rubric's own `variety` rule.
- Thirty attempts for 8 words gave a median of 26 full grids a list, of which 13 passed the variety
  rule. Five lists reached 18 **[M]**. So plan for 60 to 100 attempts a list; three awkward lists had
  4 or fewer and will need more, or will offer fewer.

## Looks

Median, over the lists, of the median rubric score of up to 18 varied full grids, best first **[M]**:

| | 5 words | 8 words |
|---|---|---|
| Pool, old lists | 220 | 153 |
| Probe, old lists | 208 | 113 |
| Pool, new lists | 200 | 164 (only the 8 lists that have any) |
| Probe, new lists | 208 | 128 |

**Search for a fixed time, keep everything, then show the best first.** Showing grids as they arrive and
stopping at 18 loses much of this: 88 instead of 128 on the new 8-word lists, 132 instead of 208 at 5 words.

Most of the loss is extra black squares and clumps of them. Steering gives each pattern a score from
the rubric terms that add up line by line, minus 10 for each black square beyond those needed to
separate its slots, and uses it in steps 3 and 5. Start the build with a **clump charge** as well: 12 for each
black on a live line at a dead position, because it joins two lattice squares. On the new 8-word lists **[M]**:

| Variant | Score | Varied grids, median | Lists with a full grid |
|---|---|---|---|
| Probe as it was | 128 | 10.5 | 20 |
| Clump charge | 150 | 9 | 19 |
| 10 completions of each placement | 126 | 15 | 20 |
| Both, and a stronger preference for looks | 162 | 8 | 20 |

So looks and variety pull against each other. Always report them together.

**12-letter words cause most of the ugly grids.** Each forces a bar of three blacks and its mirror image.
New lists with one offered a median of 6 varied grids scoring 95, against 14 scoring 152 for the rest
**[M]**. When a long word is what limits the choice, tell the setter so.

`compare.html` in this folder shows the probe's grids beside the pool's for the same words.

## What the owner picked

The owner judged `compare.html` on 2026-12-28.

- **Blind pairs, both holding all 8 words:** joint 6, pool 4.
- **All 8 words or a nicer grid with 7:** the nicer grid for 4 of 5 lists. All 8 only for the birds list.
- **The three weakest joint grids:** would not use any.

What separates the picks (`picks.py` in `scratch/setter-joint/`):

- **The rubric's score is a poor guide.** It agreed with 4 of the 9 pairs where scores differed: all four with a
  gap over 70, and none of the five with a gap of 32 or less.
- **Touching black squares are a better one.** Counting side-by-side black pairs, the owner took the grid with fewer in
  7 of 9 pairs (one tie), and no pick from the pairs had more than 26.
- **Solid 2x2 black blocks:** seven grids on the sheet had one, and all seven were turned down.

This is one person, 10 pairs, and measures chosen after seeing the answers. Test it on a new blind sheet.

**12-letter words are the cause.** All seven lists where the joint grid was turned down in parts 2 and 3
contain one; the accepted birds list does not. Lists of 8 with a full grid that has no 2x2 block and at most 26 touching pairs, among grids
the probe already found without aiming for this **[M]**:

| | New | Old | Themed | All |
|---|---|---|---|---|
| No 12-letter word | 8/9 | 9/9 | 8/8 | 25/26 |
| With one | 3/11 | 3/11 | 1/2 | 7/24 |

At 10 words it is 2 of 20 new lists.

**Changes to the design:**

1. Never offer a 2x2 black block. Prune it in the line patterns and in completion.
2. Rank by touching pairs first, then the rubric.
3. Looks come before holding every word. A nicer grid with 7 words ranks above a plain one with 8, and
   says which word it leaves out. A must-have word overrides this.
4. Drop mode is therefore part of the first build, not step 5.

## The second sheet, and what neither sheet can show

The owner judged `layouts.html` (no letters, blind) on 2026-12-29, and pointed out that they do few crosswords:
**their picks are not evidence of what setters want.** Nor are the picks of the two fresh agents.

- **Little touching against a better rubric score:** little touching in 5 of 6.
- **Joint against GNOME's templates:** joint 5, template 2, no preference 1.
- **With against without a solid 2x2, both with much touching:** no preference in 3 of 4, without in 1.
- **Would you use it:** joint grids with a 12-letter word 3 of 5, templates 1 of 3. Touching does not separate yes from no.
- **Repeats:** one the same, one from a choice to no preference.

The owner turned down more of the templates than of ours, so their eye differs from the one set of grids here that was
collected for setters. So:

- Hard limits come from grids setters are given, not from the owner. Least touching first stays as an order only,
  as a guess.
- The way to learn what is useful is to ask setters. Most paper setters must use the paper's own grids
  (`docs/research/setter-grid-start-2026.md`, section 3), so for them the look of a new grid may not matter at all.

## Who it is for, and grids on demand

From the owner, 2026-12-29: a free tool for anyone who needs to set a crossword, not for newspaper setters, who
have tools that work. A decent choice of good enough grids is table stakes. What is different is making them on
demand, not shipping a selection.

Tested on that basis at 15x15, touching limit 34, CPU on one thread, up to 18 grids shown **[M]**:

| Words wanted | 4 s: full grid / 5 or more | 24 s: full grid / 5 or more |
|---|---|---|
| none (5 runs) | 5 / 5 | 5 / 5 |
| 1 (20 lists) | 20 / 20 | 20 / 20 |
| 3 (20 lists) | 20 / 20 | 20 / 20 |
| 8 (20 fresh) | 19 / 3 | 20 / 20 |

First full or partial grid: median 0.3 to 0.7 s, worst 1.3 s. 1,779 grids checked in the 4 s runs and the 24 s run for few
words, 0 wrong. The 24 s run for few words was cut off just as it ended, by my limit of 280 s; it needs about 260 s.

Against GNOME's 149 templates, median (10th to 90th percentile):

| | Touching | Blacks | Slots | 3-letter slots | 3- or 4-letter slots |
|---|---|---|---|---|---|
| GNOME | 24 (16-32) | 65 (63-75) | 30 (28-32) | 0 (0-2) | 2 (0-6) |
| Ours, 3 words, 24 s | 18 (12-20) | 63 (63-67) | 32 (30-34) | 0 (0-2) | 6 (2-8) |
| Ours, 8 words, 24 s | 22 (16-32) | 67 (63-71) | 32 (32-34) | 2 (0-6) | 8 (4-12) |

The gap is short answers (measured before `short_cost` and `blemishes/3`; see the README). Each "more grids" request also needs a new seed, or it repeats itself.

## When not everything fits

- **Two modes, run side by side.** *Full* mode backtracks and never drops a word. *Drop* mode leaves
  out a word when no place is left for it. Both are needed: for 10 words, full mode found full grids
  for up to 13 lists but offered nothing for the rest. Drop mode found them for only 3, but offered
  every list something, holding a median of 9 words against 8 today **[M]**.
- **Must-have words** are placed first and never dropped in either mode. A failure proves nothing,
  since places are sampled and attempts are capped. Say "not found", and name the words most often left
  without a place. Untested **[R]**.
- **12 or more words:** drop mode holds about 9, the same as today **[M]**. The joint search does not help.
- **Long words.** A 12-letter word does fit a 15x15 line, in 4 positions, but each allows exactly one
  pattern, with three other squares black. That is why the pool almost never has the slot (1.4% of
  grids). Eleven of the old 8-word lists contain a 12-letter word, and all eleven got full grids **[M]**, but
  few and plain ones (see "Looks").

## Fitting the server

This was the plan. What was built is above.

- Add `"source": "pool" | "joint"` (for comparing the two), an optional `"must"` list and a time limit in seconds to
  the `match` request. Grid events keep their shape.
- New worker task: `joint(Size, Words, Must, Mode, Seed, Attempts)`. It returns filled grids, since
  each worker already holds the dictionary. Use one attempt a task, because the job can only check the
  clock when tasks come back, and one attempt at 10 words can take half a second of CPU.
- The job hands out rounds of tasks with different seeds until the time limit (suggest 6 s). After each
  round it re-chooses the best varied set from everything found and sends the whole set, and the app
  replaces what it shows. It never stops just because it has 18.
- A quarter of the tasks run in drop mode. If there is no full grid after 2 s, three quarters do.
- Memory: one probe process peaked at 388 MB after 20 lists **[M]**. Clear its look-ahead cache after each job.
- Cancelling works unchanged: the signal lands between Prolog calls, and nothing outlives the attempt.
- **Trap:** `warm_fill/6` clears the thread's random state, so the next `prng_draw/1` throws. Call
  `prng_seed_state/1` at the start of every attempt and make all draws before the fill.
- **Speed [M]:** one attempt, fills included, takes 0.08 to 0.17 s of CPU at 8 words. The first full grid took 0.2 s
  (median) and 1.0 s (worst) on one thread. For 10 words the median was 0.4 to 2 s and the worst about
  8 s. The machine was busy, so treat these as rough. With four workers, 8 words should meet the target
  of a second or two **[R]**.

## Reused and new

| Reused, unchanged | From |
|---|---|
| `slot_ok/5`, `score_grid/4`, `connected/2`, `canonical/3`, `legal/3`, `choose_varied/7` | `gridgen.pl` internals, module-qualified |
| `warm_dict/2`, `warm_fill/6`, `dict_masks/2`, `word_info/2` | the current spike |

New: `joint.pl` (tables, narrowing, search, completion; perhaps 300 lines), the server task and the
tests. No shipped engine file changes. `layout_search.pl` and `arrange.pl` do not help: they place words that must
cross each other on an open canvas, with no symmetry or lattice. Here most wanted words never meet.

## Alternatives considered

None of these was probed.

| Alternative | Why not first |
|---|---|
| Place words, then finish with `gridgen.pl`'s row search | It completes rows without looking at the dictionary |
| Build row by row with words included | A down word is only settled rows later, so mistakes show late |
| Repair near misses from the pool | Plausible, and inherits the pool's looks. A changed square alters a line, its mirror and the lines crossing them, so it needs the same tables anyway |
| Put the whole fill inside the search | Strongest pruning, most work. About half of the finished grids cannot be filled, but finding out usually takes about 0.01 s |

**What would change the choice:**

- If looks stay poor after step 4 below, use the tables to repair pool grids instead.
- If setters really need 10 or more words, add crossing checks between unplaced answers. They target the
  half of the grids that fail to fill.

## Evaluation

Run through the real server with four workers and 6 s a list, for both sizes. Use three sets: the
README's lists, **20 fresh ones from a seed nobody has used** (the reviewer's new lists are no longer
fresh once tuning starts), and themed lists with names and phrases, from the owner if possible.

The probe already meets the easy targets, so these are set above it. "Enough choice" means at least 5
varied full grids. Fresh lists, best first:

| Measure | Success | Failure | Probe on the new lists |
|---|---|---|---|
| 15x15, 8 words: lists with enough choice | 18 or more of 20 | under 14 | 18 |
| 15x15, 8 words: score, median | 150 or more | under 128 | 128 |
| 15x15, 8 words: varied full grids, median | 12 or more | under 8 | 10.5 |
| 15x15, 10 words: lists with enough choice | 10 or more of 20 | 5 or fewer | 5 |
| 13x13, 5 words: lists with a full grid | 18 or more of 20 | under 15 | 20 |
| Themed 8-word lists with enough choice | 9 of 10 | under 7 of 10 | 9 of 10, on invented themes |
| First full grid at 8 words, median wall time | under 2 s | over 5 s | 0.2 s CPU |
| **Setters would use the grids** | yes, for most lists | no | not asked; the owner is not a proxy |

Between the two columns, the owner decides. The last row outranks the rest.

**Checking correctness independently.** Neither check may share code with the generator.

1. A Python checker that reads only the finished grid: symmetry, connectivity, slot lengths, checking,
   slot count, every answer in the dictionary and used once, wanted words present. The probe's `check.py`
   does this. It passed all of the more than 5,800 filled grids it was given, 15x15 and 13x13.
2. A soundness test for the narrowing, since a wrong rejection is invisible in the output. Take filled
   pool grids that keep to the N//3 limit in their columns too, place their own answers in the same
   squares, and assert that the grid's own patterns all survive. Repeat with some answers struck from the
   dictionary. The reviewer did this for the probe; the build needs its own.

## Build order

0. **The owner looks at `compare.html`.** The riskiest question is whether the grids are nice enough, and
   the probe's grids can answer it before any code is written. Stop if the owner would not use them.
   **Done; see "What the owner picked".**
1. **Narrowing, own bits for words outside the dictionary, and the soundness test** (check 2). Stop and
   fix if a known grid is rejected.
2. **Full mode on one thread**, 8 words, with the clump charge. Stop if fewer than 18 of the 20 old lists
   get a full grid: the probe got 20, so fewer means a mistake.
3. **Best-first choice** from everything found in a fixed time.
4. **Looks and variety**, at most three rounds. Stop and show the owner if the score on the reviewer's
   new lists is still under 150, or the median list has fewer than 9 varied grids.
5. Drop mode and must-have words.
6. Server task, rounds, time limit and cancelling.
7. The evaluation, on fresh and themed lists.

## Decisions for the owner

1. **Is 8 words enough?** The research puts themed puzzles at eight to thirteen. Random words reach a
   ceiling near 10 with this dictionary. With the larger list, the joint search found full
   grids for 16/20 of the 10-word lists, against 10/20 to 13/20 with the British one, so a better word list may
   be the next thing to work on. No setter's own themes have been tried.
2. **How plain a grid is acceptable** in return for holding every word? The rubric is a stand-in; nobody
   has confirmed that its scores match a setter's eye.
3. **May grids use the looser checking rule** (`half-rounded-down`, which 27 of GNOME's 149 grids need)?
   For 10 words it found 9 lists against 6 with the same effort, before steering.

## About the probe

The 13x13 figures count only grids with the rubric's 20 to 28 slots. The probe is one thread of rough code in `scratch/setter-joint/joint/` (gitignored, at the top of the repo): `probe4.pl` is the
steered version, `check.py` the checker, `r_*.txt` the grids. It went further
than a probe strictly needs, because the open question was whether the finished grids would fill. It has
no must-have words, server or workers. The reviewer added words from outside the dictionary in a copy,
in `joint-review/` beside it. Treat it as evidence, not as a
starting point for the code.
