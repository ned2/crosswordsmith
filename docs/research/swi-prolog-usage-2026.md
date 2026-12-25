# What people are using SWI-Prolog for (2026)

**Status:** research snapshot, 2026-12-25. **Method:** read primary sources (repos,
docs, papers, forum posts, package registries) and confirmed for each entry that the
system is SWI-Prolog, not just "Prolog". **Window:** evidence from about January 2025
onwards. Dates in brackets are the latest evidence found.

**Labels:** *checked* = visible in code, docs or a paper. *Self-reported* = the user's
or vendor's own statement, with nothing independent behind it. *Inferred* = my reading.

---

## Summary

SWI-Prolog is used today mainly as a **reasoning component inside something else**: a
database, a semantic-web reasoner, a binary analyser, a rule language, or, increasingly,
an LLM agent. Ranked by strength of evidence:

| # | Use | Evidence | Strongest example |
|---|---|---|---|
| 1 | Engine inside maintained open-source software | Strong: dependency visible in code | TerminusDB; EYE |
| 2 | Academic research (rule learning, probabilistic and neurosymbolic logic, agents) | Strong | Popper; DALI2 |
| 3 | Reasoning tool for LLMs and coding agents | Strong for activity, weak for adoption | DeepClause; Prolog-as-a-tool papers |
| 4 | Teaching | Good, but few direct counts | UTN Buenos Aires; Plovdiv schools platform |
| 5 | Executable rules, contracts and policy | Good for tools, weak for deployments | Logical English 2; L4 |
| 6 | Private business and internal systems | Weak: first-person statements only | Cloud-estate auditing |
| 7 | Hobby and personal software | Good | plwm; Advent of Code |

Three conclusions:

1. **LLM-plus-Prolog is real, but mostly tool-building and research so far.** The
   maintainer reports an "apparently quickly growing number of people that use AI for
   writing (SWI-)Prolog" ([2026-12-22](https://swi-prolog.discourse.group/t/10033)). I
   found many tools and papers, and no named organisation running one in production.
2. **Several logic systems moved *to* SWI-Prolog in 2026**, from SICStus and XSB or as
   fresh rewrites (see [Movement](#movement-to-and-from-swi-prolog)).
3. **Production use exists but is nearly invisible.** I found no current, named company
   describing its own SWI-Prolog deployment in detail.

---

## 1. Engine inside maintained open-source software

- **TerminusDB**, a versioned graph database. Its largest language is Prolog (about
  7 MB, against 1.4 MB of Rust), and its
  [Dockerfile](https://github.com/terminusdb/terminusdb/blob/main/Dockerfile) builds on
  the `swipl` 11.0.2 image. Gettier
  [took over maintenance in 2025](https://terminusdb.com/blog/2025-12-08-terminusdb-12-release/).
  Latest stable release is
  [v12.0.9](https://github.com/terminusdb/terminusdb/releases) [2026-10-28]. The
  [README](https://github.com/terminusdb/terminusdb) says it is "used in production today
  by many organizations": *self-reported*, and it names none.
- **EYE**, a Notation3 semantic-web reasoner that
  [requires SWI-Prolog](https://github.com/eyereasoner/eye) [release 2026-12-17]. Its npm
  package, `eyereasoner`, runs SWI-Prolog as WASM.
  - A downstream user is the UN Transparency Protocol's
    [test suite](https://github.com/uncefact/tests-untp/tree/main/packages/untp-test-suite),
    which uses `eyereasoner` to validate graphs of supply-chain credentials [package last
    changed 2026-08-17].
- **OOAnalyzer**, in Carnegie Mellon SEI's Pharos suite, recovers C++ classes from
  compiled binaries. SWI-Prolog is
  ["the backbone of OOAnalyzer's reasoning system"](https://github.com/cmu-sei/pharos/blob/master/INSTALL.md).
  Its [Prolog rules](https://github.com/cmu-sei/pharos/commits/master/share/prolog/oorules)
  were still being changed in 2026 [rule fix 2026-04-27]. Pharos describes itself as a
  research project.
- **portage-ng**, a build planner for Gentoo Linux that
  [requires SWI-Prolog 10 or later](https://github.com/pvdabeel/portage-ng) [v1.11.0,
  2026-11-04]. It has 7 stars, so treat it as active development, not wide use.

## 2. Academic research

- **Learning rules from examples.** [Popper](https://github.com/logic-and-learning-lab/Popper)
  (Helsinki) requires SWI-Prolog [v5.0.1, 2026-06-11].
  [Louise](https://github.com/stassa/louise) is also active [2026-12-01].
- **Probabilistic and neurosymbolic logic.**
  [cplint](https://github.com/friguzzi/cplint) (Ferrara) [2026-12-13], and KU Leuven's
  [DeepLog](https://github.com/ML-KULeuven/deeplog), where SWI-Prolog is an optional
  faster backend [v5.3.2, 2026-12-22].
- **Agents and robotics.** L'Aquila rebuilt its DALI agent language on SWI-Prolog as
  DALI2 and used it to coordinate
  [simulated rescue robots](https://ceur-ws.org/Vol-4311/CARLA_regular_01.pdf) [2026-11].
- **Event streams.** [RTEC](https://github.com/aartikis/RTEC) detects events in data
  streams and is tested under SWI-Prolog [2026-12-08].
- **AGI-oriented languages.** [PeTTa](https://github.com/trueagi-io/PeTTa) compiles the
  MeTTa language to SWI-Prolog [v1.1.0, 2026-12-13]. Its author says it is
  ["actively used"](https://swi-prolog.discourse.group/t/9490) at Life-like AI, including
  for mobile robots [2026-01-23, *self-reported*].

**Sense of scale:** SWI-Prolog is a minority tool even within logic programming. I
text-searched the 39 papers in the
[ICLP 2026 technical communications](https://arxiv.org/abs/2607.17707). Five mention
SWI-Prolog outside the references, and four of those use it. Thirteen mention clingo, the
answer-set solver. This excludes the conference's journal-track papers.

## 3. Reasoning tool for LLMs and coding agents

The pattern is consistent: the model writes facts, rules or queries, and SWI-Prolog
computes the answer.

- **Research.**
  - [Training Language Models to Use Prolog as a Tool](https://arxiv.org/abs/2512.07407)
    (University of Southern Denmark) trains models to call SWI-Prolog [v3, 2026-06-25].
    Its best 3B model scored 80.2% on the GSM8K maths test, below the 86.7% it cites for
    a 7B maths model.
  - [Pennino et al.](https://arxiv.org/abs/2506.11027) use a SWI-Prolog interpreter as
    the training reward [v3, 2026-05-25].
  - [ALBI](https://arxiv.org/abs/2611.05039) pairs an LLM that proposes rules with
    SWI-Prolog as the verifier [2026-11-03].
- **MCP servers**, which let an agent call Prolog. There are at least five for
  SWI-Prolog, including the
  [maintainer's own](https://github.com/JanWielemaker/mcp) [2026-12-17],
  [PrologMCP](https://github.com/dicelab-rhul/PrologMCP) from a research group
  [2026-06-19] and [Euclid-MCP](https://arxiv.org/abs/2607.21412) [2026-08-11]. The
  GitHub repos I checked have between 4 and 9 stars.
- **Agent products.**
  - [DeepClause](https://github.com/deepclause/deepclause-sdk) runs agent workflows on
    SWI-Prolog compiled to WASM [2026-12-02; 95 stars; about 2,300 npm downloads a month].
  - [Kibi](https://github.com/Looted/kibi), a requirements tracker for coding agents,
    ships SWI-Prolog inside its npm packages [2026-12-17; labelled beta].

**Verdict:** a genuine and fast-growing use, judged by the number of separate projects.
Adoption is unproven: audiences are small and most projects are under a year old.

## 4. Teaching

- **UTN Buenos Aires**: a programming-paradigms course tells students to
  [install SWI-Prolog](https://github.com/pdep-utn/enunciados-miercoles-noche/blob/master/pages/prolog/entorno.md)
  [Prolog pages updated 2025-08; course repo active 2026-12-02].
- **A Brazilian paradigms course** lists SWI-Prolog as
  [course software](https://github.com/fabiommendes/paradigmas-2026-2) and gives a Prolog
  exam 13% of the grade [2026-11-11].
- **University of Plovdiv** built a
  [platform for secondary schools](https://ceur-ws.org/Vol-4311/PEG_regular_03.pdf) with
  SWI-Prolog as its inference engine [2026-11].
- **Online practice**: [Exercism's Prolog track](https://github.com/exercism/prolog)
  [2026-12-18], and [SWISH](https://github.com/SWI-Prolog/swish), the browser notebook
  [2026-12-23].

swi-prolog.org says
["the vast majority of downloads"](https://www.swi-prolog.org/students/) are by students.
That page is old and gives no figures, so treat it as the project's long-held belief.

## 5. Executable rules, contracts and policy

- **Logical English 2** turns controlled English for law and business into Prolog. It is
  [built on SWI-Prolog](https://github.com/LogicalContractsOrg/LogicalEnglish2) and
  replaces the original, now archived [2026-12-23]. Its sister system,
  [LPS2](https://github.com/LogicalContractsOrg/lps2), handles rules about events over
  time [2026-12-20].
- **L4**, from Singapore Management University, is a business-rules language with an
  in-browser IDE and a
  [SWI-Prolog rule engine](https://github.com/smucclaw/l4-lp) [2026-12-21].
- **ErgoAI on SWI-Prolog**: InterProlog Consulting released a
  [free browser edition](https://swi-prolog.discourse.group/t/9792) of this
  rule system [2026-08-21]. It reported 95% of tests passing. I found no source release yet.

These are working tools with demos. I found no named organisation relying on one.

## 6. Private business and internal systems

All of this is *self-reported*, but the first two accounts are specific and credible.

- **Cloud auditing.** A forum user describes an expert system that finds misconfigured
  and unused resources in a "large Cloud estate"
  ([2026-06-17](https://swi-prolog.discourse.group/t/9701/5)). A closely matching
  [Hacker News account](https://news.ycombinator.com/item?id=48177139) gives the scale as
  tens of thousands of resources [2026-05-18].
- **Retail data conversion.** A developer runs a daily converter from cash-register sales
  data to an ERP system ([2026-07-25](https://swi-prolog.discourse.group/t/9752/3)).
- **Commercial support.** The maintainer mentions work for
  ["long-term commercial customers"](https://swi-prolog.discourse.group/t/9701)
  [2026-06-17] and a project in
  ["actual production code"](https://swi-prolog.discourse.group/t/9733/2) [2026-07-13],
  without naming either.
- **Treat with caution: LogicBiz**, a point-of-sale system announced as commercial. Its
  author describes themselves as a two-month beginner, and the benchmarks are simulations.
  They later said it was
  [live at one local retailer](https://swi-prolog.discourse.group/t/9730/10) [2026-07-27].

## 7. Hobby and personal software

- [plwm](https://github.com/Seeker04/plwm), an X11 window manager [2026-04-13; 294 stars].
- [Advent of Code 2026](https://swi-prolog.discourse.group/t/9940) solutions [2026-12],
  and a [speed-coding contest](https://swi-prolog.discourse.group/t/9982) with a
  SWI-Prolog-only track planned for January 2027.
- A [home automation system](https://news.ycombinator.com/item?id=47140549) its owner says
  has used Prolog for over 20 years [2026-02-24].

---

## Movement to and from SWI-Prolog

**Towards it**

| System | Before | Now |
|---|---|---|
| DALI agents | [SICStus](https://github.com/AAAI-DISIM-UnivAQ/DALI) | [DALI2 on SWI-Prolog](https://github.com/AAAI-DISIM-UnivAQ/DALI2) |
| ErgoAI | XSB | [SWI-Prolog port](https://swi-prolog.discourse.group/t/9792), alongside the XSB version |

**Away from it, or stalled**

| System | Current state |
|---|---|
| KnowRob (robot knowledge base) | [Core rewritten in C++](https://github.com/knowrob/knowrob); Prolog is now one supported reasoner. Last commit 2025-06-04 |
| EYE's sister projects | The same group's newer reasoners, [eyeling](https://github.com/eyereasoner/eyeling) and [eyemind](https://github.com/eyereasoner/eyemind), are JavaScript and do not use SWI-Prolog. EYE itself continues |
| Alpino (Dutch parser) | Active, but building from source needs [SWI-Prolog 6.6.4](https://github.com/rug-compling/Alpino) or an old SICStus; later SWI versions do not work |
| ClioPatria (semantic-web server) | [Last commit](https://github.com/ClioPatria/ClioPatria) 2025-11-20, a jQuery update |
| Blawx (law as code) | [No commits](https://github.com/Lexpedite/blawx) since 2024-11-01 |
| Attempto APE (controlled English) | [No commits](https://github.com/Attempto/APE) since 2024-04-21 |

**Older claims not to repeat as current**

- **SecuritEase**, a New Zealand stockbroking system, is the usual commercial example. It
  contributed SWI-Prolog's CQL database library, but the mentions I found are from
  [2024 or earlier](https://swi-prolog.discourse.group/t/7206/4). Current use is
  unconfirmed, not disproved.
- **Nokia N900**: SWI-Prolog shipped on this phone, according to a
  [2011 exchange quoted on the forum](https://swi-prolog.discourse.group/t/7206/7). It is
  a discontinued product.

**Excluded because they are not SWI-Prolog:** the original DALI (SICStus), the
[Prolog–Blockly](https://ceur-ws.org/Vol-4311/PEG_regular_14.pdf) teaching tool (Ciao),
and Go services using embedded Go Prologs. SemRep, the US National Library of Medicine's
text-mining tool, was [archived in September 2026](https://github.com/LHNCBC/SemRep); I
could not confirm which Prolog it used.

---

## Usage numbers, and what they show

| Measure | Value | Caveat |
|---|---|---|
| [`swipl-wasm`](https://www.npmjs.com/package/swipl-wasm) on npm | 73,265 in the last month | See below |
| [`pyswip`](https://pypistats.org/packages/pyswip) on PyPI | 41,096 in the last month | Includes automated installs |
| [`janus-swi`](https://pypistats.org/packages/janus-swi) on PyPI | 17,735 in the last month | Includes automated installs |
| [Docker `swipl`](https://hub.docker.com/_/swipl) | 5,725 pulls in a week | Mostly build pipelines, probably |
| [Forum](https://swi-prolog.discourse.group/about) | 75 active users, 291 posts in 30 days | Small, engaged core |

**The WASM figure is not broad browser adoption.** Monthly `swipl-wasm` downloads rose
from 6,676 in June to 93,315 in October 2026. `eyereasoner`, which depends on it, rose
from 3,444 to 100,024 over the same months. Weekly counts for both then fell by more than
half from their mid-November peak. *Inferred:* most of the growth came through that one package, probably
from automated builds.

## Gaps and limits

- **Commercial use is under-reported.** The project's
  [commercial page](https://www.swi-prolog.org/commercial/) names no customers and was
  last rewritten in 2023. Private users rarely publish.
- **No job-market evidence.** My searches found no current advert I could confirm as
  asking for SWI-Prolog. Search summaries suggested that many "Prolog" listings are for
  unrelated construction software of the same name; I did not open them.
- **Selection bias.** GitHub, the forum and English-language sources dominate. Teaching is
  probably under-counted, since most course material sits behind university logins.
- **Activity is not adoption.** Commits show that someone is maintaining a project, not
  that others use it. AI-written code makes this signal weaker than it was.
- **Not covered:** paywalled proceedings (including PADL), the ICLP journal-track papers,
  and OpenAlex full-text search, which was unavailable.
