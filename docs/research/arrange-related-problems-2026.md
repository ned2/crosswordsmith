# Known problems like `arrange`, and what to borrow from them

Researched 2026-12-28. `arrange` puts a fixed list of words into one connected
crossword with as many crossings as it can. This note looks for well-studied
problems with the same shape. Ideas for `arrange` that no source makes are
marked **(our reading)**.

## Summary

| Problem | What it shares with `arrange` | What to borrow |
|---|---|---|
| Crozzle | nearly the same puzzle | hardness; earlier attempts |
| Protein folding on a lattice | connected pieces, most contacts | free one connected part, re-solve it exactly, widen when exhausted |
| Origami design | packing connected shapes, some on a square grid | nothing new: the closest tool uses a search like ours |
| Cutting shapes from sheets | dense packing | allow clashes for a while (a large change) |

The protein-folding loop is the best fit, with one change: also moving to layouts
that are equally good (see [What we found](#what-we-found)).

The [implementation plan](../arrange-implementation-plan.md) dropped an improvement
pass of this kind in Phase 1.5, because continuing the search past its first
layout found little. That measured the search, not improvement by freeing words.

## The Crozzle

A competition in the *Australian Women's Weekly*. [Binkley and Kuhn][crozzle]
give the rules: a 10 x 15 grid; words cross at a shared letter; no two words
adjacent or end to end unless crossing words cover it; all words connected. Two
rules differ from ours: words may be left out, and the score is 10 per word plus
a value for each crossing letter (2 for A-F up to 64 for Z). They argue that it
is NP-complete.

Published solvers, known to us only from abstracts and search summaries:

- [Forster, Harris and Smith (1992)][forster], and a later version with
  [depth-first search and two-level look-ahead][bond].
- [A variable neighbourhood search][vns] (in Portuguese): local search that
  changes to another kind of move when one stops helping.
- [Spring][spring] compares several solvers.

## Protein folding

In the HP model a protein is a chain on a lattice, and the best fold has the most
contacts between H units that are not neighbours in the chain. Finding it is
NP-complete ([MIT 6.849, lecture 21][mit]).

[Dotu, Cebrián, Van Hentenryck and Clote (2008)][lns] improve a fold from tabu
search with large neighbourhood search. Each step frees one contiguous stretch
of the chain, keeps the rest fixed, and re-solves the stretch by constraint
programming, up to a number of failures:

- better fold found: keep it, and reset the stretch size and the limit;
- stretch searched to the end, nothing better: free a longer stretch next time;
- limit reached first: raise the limit.

The starting stretch is 3% of the chain and its place is chosen at random. It
improved 7 of 10 folds on one benchmark (by 1.5-4.6%) and all 7 on another (by
6.5-18.7%). The runs were long, about 48 hours each.

For `arrange` **(our reading)**: the contiguous stretch becomes a patch of words
near each other, and the constraint solver becomes a complete search over ways
to put the patch back. Taking patches in order instead of at random needs no
random numbers, and gives a checkable result: no patch of that size can be
rearranged for a higher score while the rest stays put.

The paper also describes methods that work out a compact core of H units first and
thread the chain through it; they give no answer when the chain does not fit.
**(Our reading)** the like for `arrange` is to build a dense centre from the words
that cross best, then attach the others.

## What we found

A spike compared these ideas on 2026-12-28. The figures are in
[experiments.md](../experiments.md), under A-F4, and the winner is now
`prolog/crosswordsmith/layout_improve.pl`:

- The paper's loop, taking patches in order and accepting only better layouts, gets
  stuck early. It gains less than removing random words and re-placing them greedily.
- Also moving to equally good layouts not seen before puts it ahead of random removal,
  and it completes more of the lists that the greedy layouts leave unfinished.
- Freeing words that are near each other did not help.
- The better version seldom searches a patch to the end, so it gives up the checkable
  result described above.

## Origami

Origami and protein folding meet in two places.

**Moving without collision.** [Song and Amato][song] plan both paper folding and
protein folding with robot motion planning, on tree-like linked structures.
[MIT 6.849][mit] models a protein's backbone as a chain with fixed lengths and
angles. This does not apply to `arrange`: its words do not have to travel.

**Finding a good arrangement.**

- The [tree method][tree] of origami design gives each flap a circle and each
  branch between them a strip of constant width, and packs both onto the paper.
  Optimising that is NP-hard.
- [DeepMind's origami designer][deepmind] places rectangles on an integer square
  grid, by default each touching the one before, by depth-first search with
  backtracking. This is close to `layout_search.pl`. The README reports 165 of the
  200 hardest cases packed within 900 s each. No random restarts or local
  improvement were seen in the files read; not all were read.
- [DNA origami by shape annealing][dna] adds and removes segments of a path on a
  honeycomb lattice, accepting some worse steps early on.

## Cutting shapes from sheets

[Sparrow][sparrow] packs irregular shapes into a strip. It fixes the strip length,
lets shapes overlap, and moves the overlapping ones until none do; then it
shortens the strip and repeats. Pairs that keep overlapping get a higher weight.
**(Our reading)** the like here is to allow letter clashes for a while. Every check
in the engine assumes a legal grid, so that would be a rewrite.

## Not read in full

The Forster and Spring papers, the Portuguese paper, Song's papers and most of the
Sparrow paper's later sections could not be opened; what is said about them comes
from abstracts and summaries.

[crozzle]: https://www.ebb.org/bkuhn/articles/crozzle/crozzle.html
[forster]: https://dl.acm.org/doi/10.1145/143559.143598
[bond]: https://research.bond.edu.au/en/publications/automation-of-the-crozzle/
[vns]: https://www.researchgate.net/publication/237470125_Heuristicas_para_geracao_automatica_de_palavras_cruzadas
[spring]: https://dl.acm.org/doi/10.1145/162754.162887
[mit]: https://ocw.mit.edu/courses/6-849-geometric-folding-algorithms-linkages-origami-polyhedra-fall-2012/
[lns]: https://kleidi.bc.edu/clotelab/pub/lns_cp08.pdf
[song]: https://experts.illinois.edu/en/publications/a-motion-planning-approach-to-folding-from-paper-craft-to-protein-2/
[tree]: https://arxiv.org/abs/1008.1224
[deepmind]: https://github.com/google-deepmind/origami-design
[dna]: https://www.mdpi.com/2076-3417/11/7/2950
[sparrow]: https://arxiv.org/html/2509.13329v3
