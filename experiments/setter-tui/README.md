# Setter TUI spike

A throwaway experiment. It asks whether this flow works, and whether it is worth building properly:

1. Type the words you want in a puzzle.
2. See previews of grids that hold them. Every grid shown has already been filled once.
3. Pick one. Your words are locked in place.
4. Lock the answers you like, reject the ones you don't, refill the rest, save.

Nothing outside this folder was changed. There is no spec for any of it.

## Run it

Needs `swipl`, `uv` and `/usr/share/dict/british-english`.

```sh
./setup.sh                           # once: the word lists, a few seconds
uv run app.py                        # British words
uv run app.py --dict data/both.txt   # plus the bundled American list, 267,000 entries; needs over 4 GB of memory
uv run pytest -q                     # 25 tests against the real engine, about 3 minutes
```

F5 finds grids. They appear as they are found and the set improves until the time is up; moving to one stops the
search, so that nothing moves under you. A search looks for 6 seconds unless you change "Seconds to look" (1 to 600)
or start with `--seconds 30`; a bar shows how far it has got, and Escape ends it early. F6 adds 18 more that differ
from those shown. With no words typed you get blank-slate grids. Tab reaches the grids, Enter picks one.

In the editor: arrows move, Tab switches between across and down, Space locks, R refills, X rejects an answer and
refills, S saves, Escape stops a fill or goes back. Saving writes layout JSON, ipuz and Exolve files into `saved/`.

## What is here

| File | What it does |
|---|---|
| `joint.pl` | builds grids around the wanted words; see `JOINT-DESIGN.md` |
| `warm.pl` | keeps a dictionary loaded and fills a grid around locked answers or letters |
| `server.pl` | the engine as one long-lived process: JSON lines in and out, cancellable |
| `engine.py`, `puzzle.py` | the client and the puzzle being set; neither imports Textual |
| `app.py` | the two screens |
| `experiment.py` | measures searches through the real server |
| `joint_run.pl`, `joint_check.py`, `joint_test.pl` | run the search alone; check its output independently; soundness test |
| `match.pl`, `build_pool.pl` | the first version's matcher and pool of grids. Now only `dict_masks/2` and `word_info/2` are used, and the pool only by `joint_test.pl` (its header says how to build it) |

## What was measured

Through the real server with four workers, as the app runs it: 6 s, 18 grids asked for, British list, random words of
4 to 12 letters (the themed lists are invented themes). "Full" means a filled grid that holds every wanted word.

| Grid | Words wanted | Lists with a full grid | With 5 or more | Most words held, median (range) | First grid, median s (max) | Short answers, median | Touching pairs, median |
|---|---|---|---|---|---|---|---|
| 15x15 | 0 | 5/5 | 5/5 | - | 0.3 (0.3) | 0 | 17 |
| 15x15 | 1 | 20/20 | 20/20 | 1 | 0.3 (0.6) | 2 | 18 |
| 15x15 | 3 | 20/20 | 20/20 | 3 | 0.4 (0.7) | 2 | 20 |
| 15x15 | 8 | 20/20 | 20/20 | 8 (8-8) | 0.2 (0.4) | 5.5 | 25.5 |
| 15x15 | 8, themed | 9/10 | 8/10 | 8 (7-8) | 0.4 (0.7) | 4 | 24 |
| 15x15 | 10 | 14/20 | 10/20 | 10 (8-10) | 0.6 (3.5) | 7 | 26 |
| 15x15 | 12 | 0/5 | 0/5 | 9 (8-11) | 1.1 (2.0) | 6 | 26 |
| 15x15 | 15 | 0/5 | 0/5 | 9 (9-10) | 0.7 (1.1) | 6 | 24 |
| 15x15 | 20 | 0/6 | 0/6 | 9.5 (9-11) | 0.7 (1.2) | 5.5 | 26.5 |
| 15x15 | 30 | 0/5 | 0/5 | 11 (10-11) | 0.7 (1.2) | 4 | 25 |
| 13x13 | 5 | 16/20 | 12/20 | 5 (4-5) | 0.3 (0.7) | 4 | 19 |

"Short" means 3 or 4 letters. The 8-word row was measured on a quiet machine; other jobs were running for much of the
rest (load about 14 on 16 cores by the end), so those rows are if anything on the low side.

**More time helps the choice more than the reach.** The same 20 lists of 10 words, on a busier machine (load about 20 on 16
cores): at 6 s, 11 lists had a full grid and 5 had five or more; at 30 s, 13 and 12. The checker found nothing wrong in
those 592 grids. Choosing the best set stayed under about half a second with 15,000 grids found.

`joint_check.py` found nothing wrong in the 2,343 grids behind this table. The first version searched a pool of 9,000
ready-made grids instead. On other random lists it had a full grid for 6 of 20 lists at 8 words, 3 of 20 at 10, and 12 of 20 at
5 words on 13x13.

- **Cancelling works.** A fill that would run for hours stopped in 1 to 26 ms, 8 times out of 8,
  and the next fill was correct. A job still queued behind other
  long fills does not answer a cancel until a worker is free; the app never queues them like that.
- **An early cancel used to break the engine.** Prolog loads its libraries as they are first needed; a cancel in the first
  moments of the first search left one half loaded, and every later search failed or hung until a restart. The engine
  now loads them all before it says it is ready.
- **Start-up** is about 1.5 s with the British list and 3.3 s with the larger one, once its cache is written. Roughly a
  second of that is loading those libraries.
- **Memory**: 0.8 GB at most with the British list, over six searches. The larger list peaked at 4.4 GB and
  settled near 2.4 GB; the pool version used about 3 GB. Why the peak is so high is not known.
- **Word list size**: the reviewer found that parsing about 500,000 words ran out of Prolog's
  default 1 GB stack. The engine now starts with a 4 GB limit, which was enough.

A fresh reviewer checked the first version's matching and filling against brute force on 3,600 small grids and found
no wrong fill, missed placement or wrong "nothing fits". The faults they did find (double clicks,
malformed requests, the word list cache, accented letters, a rejected word staying rejected after
a stopped fill) are fixed here.

## What it does not settle

- **The word list decides how good the answers are.** The bundled list is American and full of
  phrases (`YYURYYUB`, `TITLEIII`). The British list is the system spelling dictionary: real
  words, but no phrases, no scores and many inflections. A setter needs a better one.
- **Refilling is not very different from fill to fill.** The seed picks among the first three
  candidates for a slot, so in one trial 5 to 14 of 22 free answers stayed the same. X is there
  to force a change.
- Our grids can still have more 3- and 4-letter answers than GNOME's templates, whose median is 2. The search charges
  for them, and an answer that short counts as much as three touching pairs when grids are ranked. On 35 lists of random
  words it had not been tuned on, that took the median from 5.5 to 2 at 3 words, 7 to 4 at 6 and 6 to 4 at 8, and
  touching pairs rose by about 2. Wanted words of 10 or 11 letters often force a short answer beside them. On the 20
  lists of 8 words above, run twice each way in turn on a quiet machine, it went from 8 to 5.5 and 6, and every list
  had five or more full grids both before and after.
- A stopped search shows only what had been sent: the last second's finds are lost.
- The first use of a word list is slower (2 s for the British list, 8 s for the larger one). The app
  says it is loading, but not how far it has got.
- You cannot say which words matter most, type an answer in, edit black squares or write clues.
- Going back from the editor loses the puzzle unless it was saved. Saved files cannot be reopened.

## What a real version would need

- `fill.pl`: an exported fill that takes a loaded dictionary, locked answers and letters, and
  words to avoid. This spike reaches into the module's internals.
- `core.pl`: the search seed is one fact for the whole process, so two fills cannot run side by
  side. `server.pl` gets round it by declaring it per-thread before loading.
- A spec for the joint search.
- Worker memory understood and cut.
- Possibly one single-threaded process per worker, cancelled by killing it: simpler than signalling
  threads, at the cost of about a second to restart. Not tried.
