# How cryptic setters start a grid (2026): is "fit my words to a legal grid" a real problem?

**Status:** research snapshot, 2026-12-28. **Method:** first-hand accounts from
33 setters, editors and publishers, read at source, plus a coded sample of 145
puzzles blogged on fifteensquared in 2026. The sampling rule was fixed before any
sampled post was read. **Decision it informs:** whether to prototype a free web
app where a setter enters wanted words (must-have or nice-to-have), the app finds
legal symmetrical grids that hold them, and a dictionary fills the rest.

**Labels.** **[C]** confirmed at source: I read the setter's, editor's or
vendor's own words. **[S]** second-hand: someone reporting what others do.
**[I]** inferred by me from the evidence.

**Relationship to [`cryptic-setter-research.md`](../cryptic-setter-research.md):**
this report supplies the first-hand Guardian, Telegraph and FT grid-policy
sources that document lists as missing. It also corrects one of its claims:
["seed-then-fill is universal"](#correction-seed-then-fill-is-not-universal) is
not true.

---

## Short answers

| Question | Answer | Confidence |
|---|---|---|
| **1. How often are cryptics themed?** | At least 32 of 145 sampled puzzles (22%, 95% interval 16–29%). Guardian 12/48, FT 6/48, Independent 14/49. These are lower bounds. The Independent, the most themed of the three, dropped its daily cryptic at the end of October 2026. | Medium-high that themes are a steady minority; low on the exact share |
| **2. How many words do setters start with?** | Ordinary puzzle: from none to about six, most often one to three. Themed puzzle: about eight to thirteen. | Medium. Few setters give a number |
| **3. Fixed grids or their own?** | Guardian, Times, Telegraph and FT setters work from a fixed set. The Independent let setters design their own. Telegraph setters say they may not design grids; one FT setter had a custom grid agreed in principle. I found nothing on whether Guardian or Times setters may alter one. | High on the fixed sets; low on alterations |
| **4. Is matching words to a grid a real pain point?** | Yes for themed puzzles in a fixed set, and some setters already do the app's search by hand. It is a modest problem for ordinary puzzles. Crossword Compiler's paid add-on already solves it, and GNOME Crossword Editor does much of it free on Linux. | Medium-high that the need exists; low on how many people would switch |

**Overall [I]:** the problem is real but narrow. The evidence supports a small
prototype of the *grid search*. It gives much less support to the *dictionary
fill* half, which several setters say they avoid or dislike.

---

## 1. How often are published cryptics themed?

### Counts

| Outlet | Blogger notes a theme | Theme only in comments | **Themed (lower bound)** | 95% interval | Says no theme, or none spotted | Tentative | Clue-only gimmick | Nothing said |
|---|---|---|---|---|---|---|---|---|
| Guardian | 11 | 1 | **12/48 (25%)** | 15–39% | 5 | 6 | 2 | 23 |
| FT | 5 | 1 | **6/48 (12%)** | 6–25% | 1 | 1 | 0 | 40 |
| Independent | 5 | 9 | **14/49 (29%)** | 18–42% | 5 | 3 | 1 | 26 |
| **All** | **21** | **11** | **32/145 (22%)** | 16–29% | 11 | 10 | 3 | 89 |

- **Blogger notes alone undercount.** They give 21/145 (14%, 10–21%). In the
  Independent, comments raised the count from 5 to 14.
- **The Independent's themes cluster on Tuesdays.** All 7 sampled Tuesdays were
  themed, against 7 of 42 on other days (17%, 8–31%).
- **Guardian and FT together**, the two still publishing: 18/96 (19%, 12–28%).
- **If every tentative and clue-only case were a theme**, the total would be
  45/145 (31%). Two Guardian puzzles by Paul are the closest calls: the related
  words were in the clues, not the answers. Counting them makes the Guardian 14/48.
- **Ninas and other hidden patterns** were noted in 17/145 (12%), counted
  separately. Some of those puzzles were also themed.

### Theme size in the finished grid

Fourteen of the 32 themed puzzles had a usable list or count of theme answers:
4 to 15, median 8. In one more, the setter said every across answer held a car
make or model ([Gozo, FT 18,310](https://fifteensquared.net/2026/03/05/financial-times-18310-by-gozo/#comment-733701)) **[C]**.

**These are not seed counts.** A finished grid can include theme words found
during the fill, and it leaves out wanted words that did not fit.

### Sample method

- **Rule:** every daily-cryptic post in fifteensquared's Guardian, FT and
  Independent categories, in eight whole Monday–Sunday weeks of 2026, every sixth
  week from 19 January. Quiptic, Quick Cryptic, Everyman, Genius, Inquisitor,
  jumbos, the FT Sunday puzzle and announcements were excluded.
- **Yield:** 152 posts, 7 excluded, 145 coded. The November week has no
  Independent posts because the series had ended.
- **Coding:** a puzzle is themed if several answers relate to each other or to one
  shared subject. A comment counted only if the setter confirmed it, or commenters
  named a subject with matching answers and nobody disputed it.
- **What I read:** the introduction of all 145 posts. All 145 comment threads
  (4,747 comments) were searched by keyword, not read. I read **11 threads from
  start to finish**, with very long comments cut short. A second, wider keyword
  search of the "nothing said" threads found no further themes.
- **Limits:** one coder and no second check. An unnoticed theme counts as
  "nothing said". The intervals treat puzzles as independent, but setters and
  weekdays repeat, so the true uncertainty is wider. The Times and Telegraph were
  not sampled.
- **Data:** one row per puzzle, with its URL, in
  `scratch/setter-grid-start/coded-sample.csv` (gitignored, so local only). The
  rule is in `PROTOCOL.txt` beside it.

---

## 2. How many words do setters start with?

### Ordinary puzzles: usually a few, sometimes none

- **Two or three.** Anax (Times, Independent) has "a list of two or three answers
  I'd like to place because I've got good clues for them", and builds the grid
  around them when free to design it
  ([2009](https://bigdave44.com/2009/10/12/actually-setting/)) **[C]**.
- **Three long answers.** Mev (Independent): "The grid was seeded with three long
  lights" ([2025](https://fifteensquared.net/2025/12/11/independent-12223-mev/#comment-723742)) **[C]**.
- **One entry, or three phrases.** Phi (Independent) seeded one puzzle with a
  single entry from a list of interesting words
  ([2011](https://fifteensquared.net/2011/06/17/independent-7697-phi/#comment-161645)),
  and another with "the components of three archaic terms", which is six words
  ([2023](https://fifteensquared.net/2023/08/25/independent-11504-phi/#comment-593088)) **[C]**.
- **"A few"**, with no number: Arachne (Guardian,
  [2013](https://www.crosswordunclued.com/2013/02/interview-sarah-hayes.html)) and
  the amateur setter AgentB
  ([2023](https://bigdave44.com/2023/11/27/rookie-corner-502/#comment-647399)) **[C]**.
- **Beginners are told one or two** in MyCrossword's
  [setting guide](https://www.mycrossword.co.uk/blog/becoming-a-cryptic-setter) **[C]**.

### Themed puzzles: about eight to thirteen

- Neyartha (The Hindu) lists "at least 10 theme words"
  ([2011](https://www.crosswordunclued.com/2011/02/interview-neyartha.html)) **[C]**.
- Anax calls "perhaps ten theme answers plus a modest Nina" pretty ambitious
  ([2011](https://www.crosswordunclued.com/2011/07/interview-anax.html)) **[C]**.
- Kite (Guardian) placed nine
  ([2026](https://fifteensquared.net/2026/07/11/guardian-prize-30050-kite/#comment-747041)) **[C]**.
- Amateur puzzles: Skinny had eight
  ([2018](https://bigdave44.com/2018/01/29/rookie-corner-199/#comment-340237)) and
  Prolixic thirteen
  ([2013](https://bigdave44.com/2013/06/01/ntspp-173/#comment-173251)) **[C]**.

The last three are words placed, so the starting lists may have been longer.
Incognito (The Hindu) describes that pattern: list as many theme words as
possible, then choose the grid that takes the most
([2014](https://www.crosswordunclued.com/2014/03/interview-kishore-rao.html)) **[C]**.

### Correction: "seed-then-fill" is not universal

`cryptic-setter-research.md` says "Seed-then-fill is universal", without a source.
It is **common, not universal**. One Independent setter, Maize, does say "every puzzle
is seeded somehow or other"
([2020](https://fifteensquared.net/2020/10/15/independent-10611-by-maize/#comment-437751)),
but others say the opposite about their own work **[C]**:

- Alchemi: "It's not very common for me to have a clue already worked out before I
  fill a grid"
  ([2015](https://bigdave44.com/2015/06/01/rookie-corner-060/#comment-243041)).
- Anax, on a plain puzzle: "It starts with a full grid design, then I'll pick one
  of the long lights" and search for what fits
  ([2011](https://www.crosswordunclued.com/2011/07/interview-anax.html)).
- Prolixic chose a pre-set grid and let Crossword Compiler fill it, then changed
  words that were hard to clue
  ([2011](https://bigdave44.com/2011/02/19/ntspp-054-review/#comment-68253)).
- Rishi (The Hindu): "the clue-writing begins only after the fills"
  ([2009](https://bigdave44.com/2009/10/31/from-the-top/#comment-22233)).

Suggested wording: "Many setters seed a grid with a few answers, and themed
puzzles nearly always start from a word list. Plain puzzles are also often filled
from an empty grid."

---

## 3. Fixed grid sets or their own?

| Outlet | Policy | May setters alter a grid? | Evidence |
|---|---|---|---|
| **Guardian** | Fixed set | Not found | Former Independent and Times crossword editor Brian Greer, who sets for the Guardian as Brendan, names the Guardian, Times and Telegraph as using "a fixed set" ([2013](https://www.crosswordunclued.com/2013/03/interview-brian-greer.html)) **[C]**. Qaos also says the choice of "Guardian grids" is limited ([2021](https://fifteensquared.net/2021/07/20/guardian-28502-qaos/#comment-496159)) **[C]**. A solver's count: "60-odd patterns" ([2018](https://fifteensquared.net/2018/02/07/guardian-cryptic-27426-by-picaroon/#comment-351320)) **[S]** |
| **Times** | Fixed set | Not found | Anax: "a stock of pre-designed grids" ([2009](https://bigdave44.com/2009/10/12/actually-setting/)) **[C]** |
| **Telegraph** | Fixed set, cut down in 2022 | Setters may not design their own | X-Type: "we are not allowed to design our own grids" ([2021](https://bigdave44.com/2021/06/01/dt-29690/#comment-517632)); Shamus ([2009](https://bigdave44.com/2009/11/17/dt-26088/#comment-23317)); chalicea, on the editor's "reduced set of grids" ([2022](https://bigdave44.com/2022/07/12/toughie-2885/#comment-586097)) **[C]** |
| **FT** | Fixed set | Possibly, with the editor's agreement | Alberich: "I use the paper's stock grids, as required" ([archived 2021](http://web.archive.org/web/20211207064518/http://alberichcrosswords.com/pages/gridconstruction.html)). Julius says the editor "has in principle okayed" a customised grid for one puzzle type ([2020](https://fifteensquared.net/2020/04/23/financial-times-16448-by-julius/#comment-410735)) **[C]** |
| **Independent** (ended) | Setters could design their own | Yes | Anax ([2009](https://bigdave44.com/2009/10/12/actually-setting/)); Phi, whose own designs had reached no. 360 by [2018](https://fifteensquared.net/2018/12/14/independent-10038-phi/#comment-374566) **[C]** |
| **MyCrossword** (community site) | Default templates offered | Not checked | [Setting guide](https://www.mycrossword.co.uk/blog/becoming-a-cryptic-setter) **[C]** |

fifteensquared [reported in September](https://fifteensquared.net/2026/09/21/independent-cryptic-crossword-the-future/)
that the Independent would drop its daily cryptic at the end of October 2026
**[S]**. The sample agrees: no Independent posts in the week of 9 November. That
removes the main national daily where setters drew grids to suit their words, so
choosing from a fixed set now matters more **[I]**.

---

## 4. Is matching words to a grid a real pain point?

### Evidence that it is

- **Greer** says a fixed set "makes construction of themed puzzles much more
  difficult", and that working within the Guardian's grids "is quite difficult"
  ([2013](https://www.crosswordunclued.com/2013/03/interview-brian-greer.html)) **[C]**.
- **Qaos**, a Guardian setter of themed puzzles: "the distribution of thematic word
  lengths often restricts what Guardian grids can be used"
  ([2021](https://fifteensquared.net/2021/07/20/guardian-28502-qaos/#comment-496159)) **[C]**.
- **Arachne**'s method: "Have a few satisfactorily clued words in advance. Choose
  grid to suit. Pull hair out trying to fill rest of grid."
  ([2013](https://www.crosswordunclued.com/2013/02/interview-sarah-hayes.html)) **[C]**.
- **Anax** may get "75% through the grid fill and have to scrap it and restart",
  which "can account for several hours"
  ([2011](https://www.crosswordunclued.com/2011/07/interview-anax.html)) **[C]**.
- **Clarity Media**, a commercial publisher, uses the app's own terms. Clients send
  "must-have words and others that would be nice-to-have", and "filling a grid
  around must-haves can be very difficult"
  ([undated](https://clarity-media.co.uk/puzzleblog/writing-themed-crossword-puzzles)) **[C]**.

**Several setters already follow the app's workflow:**

- Grub (amateur) fits theme words by hand: "cycle through all of the Guardian grids
  and pick from the grids with the most words in"
  ([2019](https://bigdave44.com/2019/06/17/rookie-corner-271/#comment-380946)) **[C]**.
- smutchin: "start with certain words or phrases that I specifically want to
  include, choose a grid that will accommodate them and then use Crossword
  Compiler's autofill"
  ([2009](https://fifteensquared.net/2009/02/17/general-crossword-discussion/#comment-71506)) **[C]**.
- Incognito, Skinny, Arachne and AgentB describe the same first step **[C]**.

### Evidence that it is not

- **Good software makes it manageable.** Neyartha: "creating themed puzzles is not
  as difficult as it sounds if proper use of available software tools is made"
  ([2011](https://www.crosswordunclued.com/2011/02/interview-neyartha.html)) **[C]**.
- **Themes bend.** In a ghost theme "you can always abandon one of your theme
  words" (exit, [2019](https://bigdave44.com/2019/08/17/ntspp-497/#comment-386878)).
  Radler swaps theme words between symmetrical slots until something works
  ([2015](https://bigdave44.com/2015/04/27/rookie-corner-055/#comment-239875)) **[C]**.
- **Coot** did not feel a ghost theme plus a pangram made setting materially harder
  ([2021](https://bigdave44.com/2021/07/19/rookie-corner-380/#comment-527612)) **[C]**.
- **The grid is the short part for some.** Anax says the fill comes down to "less
  than an hour" with practice, and that the main pleasure is writing clues
  ([2009](https://bigdave44.com/2009/10/12/actually-setting/)) **[C]**.
- **Some do not want it automated.** silvanus says letting software fill the grid
  "takes away a lot of the enjoyment"
  ([2020](https://bigdave44.com/comment/previous-comments/comment-jan-dec-2020/#comment-461087)).
  AgentB calls autofill "trite to say the least"
  ([2023](https://bigdave44.com/2023/11/27/rookie-corner-502/#comment-647399)).
  Clarity Media says filling by hand is "the only real way to get a very good grid
  fill" for a themed puzzle **[C]**.

Much of the complaint is about what comes *after* the grid is chosen: filling the
rest without obscure words. A search that only tests whether the wanted words fit
would miss that. It needs to test whether the rest can be filled well **[I]**.

### What setters use today, and whether it is already solved

| Tool | Cost and platform | Searches a grid set for the user's words? | What is missing |
|---|---|---|---|
| **Crossword Compiler + Pro Grid Filler** | Paid add-on, Windows | **Yes.** ["Fit theme words"](https://crossword-compiler.com/en/help/html/themeplace.htm) "scans all the available grid patterns", offers symmetrical placement and shows a partial fit when not everything fits **[C]** | No must-have/nice-to-have marking described **[I]** |
| **GNOME Crossword Editor** | Free, Linux | **Yes, since February 2026.** ["Almost a thousand curated blank grids"](https://blogs.gnome.org/jrb/2026/02/16/crosswords-0-3-17-circle-bound); theme words "filter the templates to only show those that fit" **[C]** | [Its design](https://jrb.pages.gitlab.gnome.org/crosswords/devel-docs/designs/crosswords-editor/theme-words.html) requires every word to fit and does not rank results **[C]**. I don't know how many grids suit British cryptics |
| **Exet** | Free, browser | **No search described.** It prefers the user's words when filling one grid, or helps grow a grid around them ([README](https://github.com/viresh-ratnakar/exet)) **[C]** | A search across a set of grids **[I]** |
| **MyCrossword** | Free, browser | **None described** in its [user guide](https://www.mycrossword.co.uk/crosswords/user-guide), which covers slot-by-slot word suggestions **[C]** | A search across grids **[I]** |
| **By hand** | Free | The setter tries grids in turn | Time |

Qxw is covered in
[`setter-tool-landscape-2026.md`](setter-tool-landscape-2026.md); I did not
re-test it. All the tool findings come from documentation, not from running the
tools.

Greer thinks most setters use Crossword Compiler
([2013](https://www.crosswordunclued.com/2013/03/interview-brian-greer.html))
**[S]**. How many own the Pro Grid Filler is unknown.

**The gap [I]:** I found no free browser tool that searches a newspaper's or the
setter's own grids and ranks partial matches by which words matter most.

---

## What this means for the app

### The case for a prototype

1. Established Guardian setters say the fixed set restricts themed puzzles, and
   four national papers work from fixed sets.
2. Setters already do this search by hand or in paid software, so the workflow
   does not have to be taught.
3. The paid market leader and a free Linux editor have both built the feature. The
   free browser version appears to be missing.

### The case against

1. **It is already solved for many likely users.** Greer says most setters
   use Crossword Compiler, and I found nobody asking for a free replacement for
   its paid add-on.
2. **The need is occasional.** About one in five Guardian and FT puzzles in the
   sample was visibly themed, and themes cluster on certain setters. With two or
   three seeds, many grids will do.
3. **The audience is small, and an outlet has gone.** With the Independent closed,
   likely users are mostly amateur and community setters. I have no figure for how
   many there are.
4. **The fill may put setters off.** Those who care most about quality are the most
   sceptical of automatic filling.

### If a prototype goes ahead [I]

- Build the grid search first. Rank grids by must-have words placed, then
  nice-to-have words, then how well the remaining slots can be filled.
- Show near misses ("8 of 10 fit; these two don't"). Setters drop and swap words,
  so an all-or-nothing answer is less useful.
- Support small inputs of one to three words as well as lists of eight to thirteen.
- Let setters load their own grids. Check the rights before bundling any
  newspaper's set; I did not look into them.
- Make the fill optional and editable, offering candidates for each slot.
- **Cheapest test:** show a rough version to five to ten setters on MyCrossword or
  in Big Dave's Rookie Corner, and ask what they used for their last themed grid.
  Stop if most already have the Pro Grid Filler or shrug at the results.

---

## What remains unknown

- Whether Guardian or Times setters may alter a stock grid.
- How often Times and Telegraph puzzles are themed.
- How many setters own the Pro Grid Filler, and how many would switch.
- How many wanted words setters drop. Published grids do not show it.
- How typical these accounts are. People who write about setting online are not a
  random sample, and many of the accounts are more than ten years old.

## Sources I could not use

- **theguardian.com** refused the request (HTTP 403), so none of its articles are used.
- **Sites that block AI crawlers.** I fetched some pages before noticing that the
  sites' robots.txt files disallow this kind of access: phionline.net.nz,
  timesforthetimes.co.uk, theallusionist.org, inkl.com, uk.news.yahoo.com,
  flathub.org and xteddy.org. I deleted those pages and used nothing from them.
  This cost some evidence on Times themes and the Sunday Express.
- **Alberich's site** was read from the Wayback Machine copy.
- **fifteensquared** asks for 20 seconds between requests. I kept to that except
  for the first two requests and one later one.

---

## Quote table

All rows are first-hand and were checked against the source page, except where
marked. "Q" is the question the quote bears on.

| Setter or editor | Outlet | Date | Q | Quote |
|---|---|---|---|---|
| Brian Greer (Brendan) | Guardian, Times, Telegraph; former editor | [2013-03-07](https://www.crosswordunclued.com/2013/03/interview-brian-greer.html) | 3, 4 | "it makes construction of themed puzzles much more difficult" |
| Sarah Hayes (Arachne) | Guardian, Independent | [2013-02-26](https://www.crosswordunclued.com/2013/02/interview-sarah-hayes.html) | 2, 4 | "Choose grid to suit. Pull hair out trying to fill rest of grid." |
| Qaos | Guardian | [2021-07-21](https://fifteensquared.net/2021/07/20/guardian-28502-qaos/#comment-496159) | 3, 4 | "the distribution of thematic word lengths often restricts what Guardian grids can be used" |
| Kite | Guardian | [2026-07-11](https://fifteensquared.net/2026/07/11/guardian-prize-30050-kite/#comment-747041) | 2, 4 | "sometimes difficult to get more in and avoid obscurities when some words are quite long" |
| Anax | Times, Independent | [2009-10-21](https://bigdave44.com/2009/10/12/actually-setting/) | 2 | "a list of two or three answers I'd like to place because I've got good clues for them" |
| Anax | Times, Independent | [2011-07-29](https://www.crosswordunclued.com/2011/07/interview-anax.html) | 2, 4 | "have to scrap it and restart. It does happen, and it can account for several hours" |
| Roger Squires (Rufus) | Several nationals | [2011-11-09](https://www.crosswordunclued.com/2011/11/interview-roger-squires.html) | 3 | "I have settled on a selection of grids for each outlet that are relatively easy to fill" |
| Tom Johnson (Gozo, Maskarade) | FT, Guardian | [2013-11-14](https://prospectmagazine.co.uk/essays/51756/one-hundred-down) | 3 | "Most newspapers have a stock of standard grids for compilers to use" |
| Alberich | FT, Independent | [archived 2021-12-07](http://web.archive.org/web/20211207064518/http://alberichcrosswords.com/pages/gridconstruction.html) | 3, 4 | "I make changes to the stock grids if I can't otherwise fit in the words required for a theme" (about his puzzles generally, not specifically the FT) |
| Julius | FT | [2022-08-10](https://fifteensquared.net/2022/08/10/financial-times-17169-by-julius/#comment-542645) | 3 | "the grid library is quite restrictive" (about alphabetical jigsaws) |
| Bradman | FT | [2020-05-22](https://fifteensquared.net/2020/05/22/financial-times-16483-by-bradman/#comment-413925) | 3 | "It's easier of course to get the balance right if you can devise your own grids" |
| Chalmie | FT, Independent | [2015-07-24](https://fifteensquared.net/2015/07/23/financial-times-14990-by-io/#comment-282469) | 3 | "I tend to compose using FT grids unless I've got a very specific thematic idea" |
| Shamus | Telegraph | [2009-11-17](https://bigdave44.com/2009/11/17/dt-26088/#comment-23317) | 3 | "we do not create our own grids but work within a range approved by the Telegraph" |
| X-Type | Telegraph | [2021-06-01](https://bigdave44.com/2021/06/01/dt-29690/#comment-517632) | 3 | "we are given a limited range of ready-made grids to use; we are not allowed to design our own grids" |
| chalicea | Telegraph Toughie | [2022-07-12](https://bigdave44.com/2022/07/12/toughie-2885/#comment-586097) | 3 | "a reduced set of grids that we may use" |
| Phi | Independent | [2018-12-14](https://fifteensquared.net/2018/12/14/independent-10038-phi/#comment-374566) | 3 | "Some are one-offs to accommodate a theme" |
| Phi | Independent | [2026-10-02](https://fifteensquared.net/2026/10/02/independent-12476-by-phi/#comment-756289) | 2 | "This all started when I came across JEJUNE in a novel" |
| Knut (also Julius) | Independent | [2017-02-16](https://fifteensquared.net/2017/02/14/independent-9466-knut/#comment-324723) | 3 | "This is very much a DIY grid" |
| Mev | Independent | [2026-05-28](https://fifteensquared.net/2026/05/28/independent-12367-mev/#comment-742371) | 2 | "This grid was seeded with EDNA CLARA BEST" |
| Maize | Independent | [2020-10-15](https://fifteensquared.net/2020/10/15/independent-10611-by-maize/#comment-437751) | 2 | "every puzzle is seeded somehow or other" |
| Atrica | Independent | [2024-10-22](https://fifteensquared.net/2024/10/22/independent-11867-by-atrica/#comment-655921) | 4 | "a very unwelcome inclusion in the grid made necessary by the theme words" |
| Joshua Kosman and Henri Picciotto | The Nation (US) | [2012-05-31](https://www.thenation.com/article/archive/chicken-and-egg/) | 2 | saved clue ideas are "the structural beams" of a new grid |
| Kishore Rao (Incognito) | The Hindu | [2014-03-21](https://www.crosswordunclued.com/2014/03/interview-kishore-rao.html) | 2, 4 | "Then I chose a grid which can accommodate as many of this as possible" |
| Neyartha | The Hindu | [2011-02-21](https://www.crosswordunclued.com/2011/02/interview-neyartha.html) | 2, 4 | "creating themed puzzles is not as difficult as it sounds" |
| Rishi | The Hindu | [2009-11-18](https://bigdave44.com/2009/10/31/from-the-top/#comment-22233) | 2 | "the clue-writing begins only after the fills" |
| Alchemi | Outlet not checked | [2015-06-01](https://bigdave44.com/2015/06/01/rookie-corner-060/#comment-243041) | 2 | "It's not very common for me to have a clue already worked out before I fill a grid" |
| Prolixic | Big Dave's blog | [2013-06-02](https://bigdave44.com/2013/06/01/ntspp-173/#comment-173251) | 2, 4 | "amazed to find a grid that would include the 13 remaining words" |
| Starhorse | Big Dave's blog | [2015-11-30](https://bigdave44.com/2015/11/30/rookie-corner-086/#comment-263206) | 4 | "very difficult to find a grid that is both fair and fits what you want to do" |
| silvanus | Outlet not checked | [2020-09-28](https://bigdave44.com/comment/previous-comments/comment-jan-dec-2020/#comment-461087) | 4 | "takes away a lot of the enjoyment" |
| Grub | Amateur | [2019-06-18](https://bigdave44.com/2019/06/17/rookie-corner-271/#comment-380946) | 4 | "cycle through all of the Guardian grids and pick from the grids with the most words in" |
| Skinny | Amateur | [2018-02-02](https://bigdave44.com/2018/01/29/rookie-corner-199/#comment-340237) | 2, 4 | "the one that CC could fit the most words from my list in" |
| AgentB | Amateur | [2023-11-27](https://bigdave44.com/2023/11/27/rookie-corner-502/#comment-647399) | 2, 4 | "I have a few favourite clues I'll want to put in so select the grid based on that" |
| smutchin | "very limited experience" | [2009-03-01](https://fifteensquared.net/2009/02/17/general-crossword-discussion/#comment-71506) | 2, 4 | "choose a grid that will accommodate them" |
| exit | Outlet not checked | [2019-08-18](https://bigdave44.com/2019/08/17/ntspp-497/#comment-386878) | 4 | "you can always abandon one of your theme words" |
| Clarity Media | Commercial publisher | [undated](https://clarity-media.co.uk/puzzleblog/writing-themed-crossword-puzzles) | 4 | "Filling a grid around must-haves can be very difficult" |
