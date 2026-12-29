# WASM browser client + SDK

Runs crosswordsmith's complete four-verb engine in the browser under
SWI-Prolog's WASM runtime — no server, the work happens client-side in a Web
Worker, consumed through a typed JS SDK facade. Strategy and wire contract:
[`docs/plans/wasm-sdk-strategy.md`](../docs/plans/wasm-sdk-strategy.md); the
build substrate: [`docs/plans/wasm-browser-deployment.md`](../docs/plans/wasm-browser-deployment.md);
VM cost model: [`docs/research/swi-vm-wasm-performance.md`](../docs/research/swi-vm-wasm-performance.md).

> ✅ **Validated end-to-end in headless Chrome (2026-08-22):** all four product
> verbs run off the main thread and drive the **same engines** as the CLI,
> including in-memory `fill` parity against the committed CLI golden. Gates
> cleared: **#2**
> inference parity (native↔wasm; exact at 10.1.10, now within 2%, see the Test
> section) and **#1** a large search
> completing in-browser with the UI responsive and a prompt `terminate()`
> cancel. The spike's `Module:Pred` reaches are gone: the Prolog side is the
> exported `browser_dispatch/3` spine (`prolog/crosswordsmith/browser.pl`).

## Layout

| Path | What |
|---|---|
| `sdk/` | the JS/TS SDK: `crosswordsmith.mjs` (`createCrosswordsmith()` facade) + hand-written `crosswordsmith.d.ts` |
| `client/` | the engine assets — served as static files; `harness.html` is the minimal SDK consumer (smoke/diagnostic page) |
| `build/build-wasm.sh` | reproducible build: emsdk + deps → `swipl-web` → app `.qlf` → provenance manifest. Pins in `build/pins.sh`; guards in `build/verify-pin.sh`; manifest stamping in `build/stamp-manifest.sh` |
| `THIRD_PARTY_NOTICES.md` | the redistribution notice for what the built bundle ships — self-contained, verbatim licence texts verified against the pinned sources (SWI-Prolog + the vendored components the profile image actually links, zlib, Emscripten runtime, crosswordsmith; future UKACD18 obligation). Scoped to the crosswordsmith-web profile: PCRE2 and the nlp/semweb/clib-crypto notices left with their packages (payload plan Phase 3). `stamp-manifest.sh` copies it into `client/` so a deploy of that directory ships it; keep it reachable from any site serving the bundle |
| `test/` | native + headless-Chrome regression tests (Playwright + system Chrome); `run_all.sh` is the one-command battery (`make test-wasm`) |

### `sdk/`
| File | Role |
|---|---|
| `crosswordsmith.mjs` | `createCrosswordsmith()` — spawns + warms the engine Worker (plus a standby spare per the `sparePolicy` option: `eager` default \| `idle` warms after the first response \| `lazy` never pre-warms — payload plan Phase 5; recovery/latency numbers below), id-correlated single-flight queue, `AbortSignal` cancel = `terminate()` + spare promote with generation fencing, engine-sourced `capabilities()`. Options: `assetBaseUrl` (the engine-asset directory), `workerUrl` (default `worker.js`; pass the manifest's hashed worker to serve it immutable), `stackLimit`, `heartbeat`, `sparePolicy`. `randomSeed()` draws the app-side regenerate seed in `[0, 1e9]`. |
| `crosswordsmith.d.ts` | the envelope + typed inputs/results for all four verbs (DEC-5); arrange/fill layouts and transform results are locked against the goldens by `test/golden_type_check.mjs` |

### `client/`
| File | Role |
|---|---|
| `worker.src.js` → `worker.js` | the SWI-Prolog WASM instance, off the main thread. **Edit `worker.src.js`**; the deployable `worker.js` is a gitignored build output that `build/stamp-manifest.sh` generates from it with the content-hashed asset names stamped into its `ASSET_NAMES` line, so the worker loads the hashed set without fetching `build-manifest.json`. An unstamped copy (`ASSET_NAMES = null`, e.g. `worker.src.js` copied as `worker.js` into a hand-staged dev dir) uses the plain names. Speaks the v1 envelope RPC: `{type:"request", request:{v,id,verb,params}}` → `{type:"response", id, envelope}`; **JSON in, JSON out**, verb/payload as **bound** forEach variables. Start-up is instrumented with `performance.mark("xws:<phase>")` marks (see [Start-up timing](#start-up-timing)). |
| `solve_browser.pl` | the qcompile load root — browser-specific and explicit: imports the shared core plus all four product engines (`arrange`/`lint`/`export`/`stockgrid`/`fill`) and `browser`, exporting `browser_dispatch/3` into `user`. `run_all.sh` gates that fill + stockgrid are actually folded into the qlf. |
| `harness.html` | minimal SDK consumer + test host (`?noauto` for the raw-worker probes) |
| `probe.html` | diagnostic page (library resolution / json autoload); use if the browser path breaks |
| `swipl-web.{js,wasm,data}`, `crosswordsmith.qlf`, `crosswordsmith.prc` | **build outputs — gitignored**, produced by `build/build-wasm.sh`. `crosswordsmith.prc` is the **saved state the worker boots from**, handed to the engine in memory (`PL_set_resource_db_mem`, no `-x` file): SWI's boot code + `library(wasm)` + the app + its libraries as one lean runtime-class state (`build/make-state.sh`, saved by the wasm swipl under node from the image's preload tree with a patched qsave, stored uncompressed). The `.qlf` is the input it is made from and is no longer shipped |
| `swipl-web.deferred.wasm` | **build output — gitignored**: the C functions that start-up and ordinary requests do not run, split out of `swipl-web.wasm` by `build/split-wasm.py`. The worker loads it by itself (see [The deferred file](#the-deferred-file)). Its hashed copy is a `swipl-web.<sha256:12>.wasm` like the main one; `"deferred": true` in the manifest tells them apart |
| `swipl-web.wasm.symbols`, `swipl-web.deferred.wasm.symbols` + `swipl-web.<wasm sha256:12>.wasm.symbols` | **build outputs — gitignored, never deployed**: each wasm's symbol map (`N:name` per line, resolving a profiler's `wasm-function[N]`), written with the split; the hashed copies name the exact wasm they describe |
| `build-manifest.json` + content-hashed copies (`swipl-web.<sha256:12>.js` …) + `THIRD_PARTY_NOTICES.md` copy | **build outputs — gitignored**, stamped by `build/stamp-manifest.sh`: per-artifact sha256 + buildId + swipl commit/submodule SHAs + toolchain pins, plus the licence notice copied in so the bundle is self-contained (`licenses` in the manifest names the sibling file). The generated `worker.js` carries the hashed names itself (stamped in; the manifest is provenance only, never fetched) — a CDN deploy ships the hashed set + `worker.js` + the manifest + the notice, so a partial redeploy can't pair a new js with a stale cached wasm/qlf. Deploy the hashed files before `worker.js`: it is the one mutable entry point (serve it revalidated) |
| `worker.<sha256:12>.js` | **build output — gitignored**, stamped by `build/stamp-manifest.sh` next to `worker.js`: the same code with whole-line comments and blank lines stripped (~10 KB raw / ~3.0 KB br vs ~25.6 / ~8.2 KB), under a content-hashed name recorded in the manifest's `"worker"` record (outside `artifacts` and the `buildId`: it is derived from the engine set). A consumer that reads that name (e.g. at its own build time) passes it as the facade's `workerUrl` option and serves it **immutable**, saving the `worker.js` revalidation round trip at every engine start. `worker.js` is unchanged and remains the default. The stamp fails if a code line of the worker has a template literal or block comment (the line strip would not be safe) |

## Design rule: no single consumer

The bundle serves any page that wants a crossword engine. A particular site can
prompt an optimisation and supply evidence for it, but must not define it:

- **No build choice depends on one consumer's inputs.** What to trim, defer or
  profile is decided by what no verb can reach, or by a profile covering every
  verb, varied inputs and the error paths. Never by what one site happens to
  call.
- **Every verb works by default**, with only the shipped files and
  `createCrosswordsmith()`. A page may add a head start or better caching, but
  the engine must load everything it needs itself.
- **Trade-offs between consumers are options** (as `sparePolicy` is), with a
  general default. Anything that stores data in a visitor's browser is opt-in.
- **Measure more than first load.** A change that trades engine speed for size,
  or alters start-up, also needs a before/after run of
  `make bench-wasm-workloads`: a small and a large arrange, a dictionary fill,
  and repeated solves on one engine.

## Wire contract (v1)

One generic Prolog entry (`browser_dispatch/3`) dispatches every verb; replies
are a discriminated envelope (strategy §4):

```jsonc
{ "v": 1, "id": "r-1", "verb": "arrange", "status": "success", "result": { /* layout */ } }
{ "v": 1, "id": "r-1", "verb": "arrange", "status": "failure",
  "detail": { "reason": "no_interlock" | "grid_too_small" | "unplaceable_words", "words": [] } }
{ "v": 1, "id": "r-1", "verb": "arrange", "status": "error",
  "error": { "type": "validation" | "budget_exceeded" | "resource_exhausted"
           | "unknown_verb" | "unsupported_version" | "internal", "message": "…" } }
```

Verbs on the spine: **arrange**, **lint**, **export**, **fill**,
**capabilities**.

- **arrange** params (DEC-6): `size` (default 15), `mode` (`"fixed"` | `"max"`
  tight crop), `bestEffort`, `seed` (integer ≥ 0; not combinable with
  `bestEffort`).
- **lint** params: `layout` (a canonical arrange result), `profile`
  (`toc` | `blocked-uk` | `american` | `barred-ximenean`, required),
  `allowAsymmetry` (default false). The report is the success result — a FAIL
  verdict is an answer, not an error (the CLI's verdict-as-exit-code is a
  shell convention).
- **export** params: `layout` + `to` (`"ipuz"` → the ipuz v2 JSON document
  itself; `"exolve"` → `{format:"text", body}`).
- **fill** params: `grid` (the existing `{name,size,mask}` stock-grid object),
  `dictionary` (UTF-8 word-list text; plain or `word;integer-score`), optional
  `seeds` (canonical or thin §6.6 fragment), `minScore` (default 1), `budget`
  (default 800,000,000), and reproducible `seed`. The app owns fetching and
  caching dictionary text; a fresh alternative passes `randomSeed()` as
  `seed`. Success is the canonical fill layout, infeasibility is
  `failure/detail.reason:"no_fill"`, and an exhausted budget is the existing
  `budget_exceeded` error.
  - **Large word lists.** The worker's 256 MB stack limit bounds the list, and
    how much of it counts depends on the grid: only words matching a slot length
    are indexed. The 172,823-word `enable1` list fills 13x13 to 21x21 fixture
    grids in 2-3 s on a desktop; the 252,200-word `cwl50` on `amer11` does not
    fit (`resource_exhausted`). Near the limit the outcome can vary from one
    request to the next, because it depends on when garbage is collected: a grid
    with slots of 12 different lengths and `enable1` fits only sometimes.
    Raising `stackLimit` helps on desktop only.
  - **Memory.** The limit covers the Prolog stacks, not the whole worker: these
    fills take about 500 MB of WASM memory, which is untested on phones. Later
    requests reuse that memory, so it does not grow with each fill, but a
    browser only gets it back when the worker ends (`dispose()`).
  - **Time.** A hard grid can search for minutes before the default budget ends.
    Set `budget`, or let the user cancel.

"Cancelled" is a JS-side `CancelledError` rejection, never an envelope — a
terminated worker posts nothing.

### Start-up timing

`worker.js` marks each start-up phase boundary with
`performance.mark("xws:<phase>")` (visible on the worker thread in a Chrome
trace) and returns them in the warm reply, `{type:"warmed", timing:{timeOrigin,
marks:{<phase>: startTime, …}}}`: worker-clock milliseconds, in firing order.
The facade ignores `warmed`; this is profiling data, not contract. Each mark
ends a phase:

| Mark | Fires | Phase it ends |
|---|---|---|
| `start` | first statement of `worker.js` | worker creation → script fetched and parsed |
| `state-request` | at worker start, before `importScripts`: the saved state's (`crosswordsmith.prc`) download starts here, overlapping the engine's start-up | (≈ 0) |
| `engine-js` | after `importScripts` | `swipl-web.js` fetch + evaluate |
| `boot` | `init()`, before `SWIPL({…})` | (gap until the first `warm`) |
| `wasm` | first `preRun` entry | the remaining wait for the `.wasm` (downloaded and stream-compiled from worker start, overlapping `importScripts`) + instantiate |
| `state-fetched` | first `preRun` entry's handler, once the state's bytes are in hand | the remaining wait for the state download (≈ 0 when it finished first) |
| `data` | `monitorRunDependencies(0)`: both run dependencies released | the `.data` (ABI + the autoload `INDEX.pl` files) in the FS, and the state's bytes in hand |
| `prolog-init` | start of SWI's `onRuntimeInitialized` (wrapped) | Emscripten runtime init |
| `pl-initialised` | `PL_initialise` returns (wrapped `Module._PL_initialise`) | copying the state into the wasm heap and presetting it as SWI's resource database (≈ 1 ms), then `PL_initialise`: loading it, i.e. SWI's boot code + `library(wasm)` + the app + its libraries |
| `runtime` | first line of `SWIPL().then` | prolog.js's `use_module(library(wasm))` (already in the state: near zero) and its flag goals |

The app is part of the state, so there is no consult phase after `runtime`:
before the saved state (commit history: `qlf-request` / `qlf-fetched` /
`qlf-loaded`) `pl-initialised` loaded only `boot.prc`, `runtime` covered
`library(wasm)` + the autoload index, and `qlf-loaded` the app `.qlf` and its
21 library `.qlf` files.

There is no `manifest` mark any more: the worker used to fetch
`build-manifest.json` with a synchronous XHR before `importScripts` (a
`manifest` mark between `start` and `engine-js`); the hashed names are now
stamped into `worker.js`, so `start → engine-js` is the `swipl-web.js` load
alone. The timing hooks only observe. Never pass `onRuntimeInitialized` (SWI's
pre-js overwrites it); `preRun` must be an array (the `.data` loader pushes onto
it).

**Early downloads.** The worker starts the saved state's download and the `.wasm`
download + streaming compile (`WebAssembly.compileStreaming`) at worker start,
before `importScripts(swipl-web.js)`, so neither waits for the engine js. The
`.wasm` reaches Emscripten through `instantiateWasm`, which only instantiates
the already-compiled module and hands it to Emscripten's `receiveInstance`.
That hook cannot report failure, so `init()` races `SWIPL()` against the
early compile's failure: a missing or non-2xx `.wasm` (or state) rejects
`init()` with `"<asset> fetch failed: HTTP <status>"` instead of hanging, and
a `.wasm` not served as `application/wasm` falls back to an ArrayBuffer
compile with a console warning. `error_probe.mjs` covers all three
(`missing-asset:*`, `wrong-mime:wasm-falls-back`).
`headless.mjs` checks the exact mark set and order, so an engine bump that
moves a hook fails the battery instead of silently dropping a mark.

### The deferred file

`swipl-web.wasm` holds only the C functions that start-up and ordinary requests
run. The rest, about a third of the download, is in `swipl-web.deferred.wasm`.
Consumers need no code for it: the worker loads it

- in the background, once the engine has been idle for 3 s after a reply. Any
  request restarts the wait, so the load never competes with a burst of work. A
  spare engine gets no requests, so it never loads the file; once promoted it
  does, normally from the HTTP cache;
- or at the first call into it, if that comes earlier. C code is waiting for the
  result, so the worker then loads it synchronously. Inputs that do this are
  rare: a verb with non-ASCII characters, a number with thousands of digits. If
  the background download is already under way, Chrome lets the two share it.

A background download is given up after 10 s without a byte, however long it
takes in all. A synchronous one blocks the worker, which therefore cannot see
progress: it gets 60 s in all, and can be cancelled from the page as usual.

| When the file is missing, corrupt or stalled | |
|---|---|
| background load | a console warning; the engine goes on working, and tries again after a later reply (three times at most) and whenever a request needs the file |
| a request needs it | that request's promise **rejects** with `engine worker error: … swipl-web.deferred.wasm could not be loaded: …`. It is not an error envelope: C code was stopped halfway, so the worker posts nothing more, and the SDK replaces it. Queued and later requests are served, and one that needs the file tries again |

A raw-worker client sees `worker.onerror` and must start a new worker. Two marks
record the loads: `xws:deferred-loaded` (background) and
`xws:deferred-on-demand`.

## Build

One script does the whole thing (emsdk activate → stage zlib → build
`swipl-web` from our pinned commit with the crosswordsmith-web package
profile → relink the profile image → copy artifacts → qcompile the app
`.qlf` → save the state → split the `.wasm`):

```bash
wasm/build/build-wasm.sh          # verifies the swipl-devel pin; won't move a shared HEAD
```

It's idempotent-ish (skips already-staged deps) and drops all outputs into
`client/` (gitignored), finishing with `build-manifest.json` + content-hashed
artifact names (`wasm/build/stamp-manifest.sh` — provenance + CDN cache
safety).

**Same files everywhere.** The same source gives byte-identical published
files whichever folder or machine they are built on, and none of them contains
the builder's folder names. Before this, the state, the `.js` and the `.wasm`
all carried absolute paths, so building in another checkout changed the hashed
names and made visitors download an unchanged engine again. What it takes:

- *C code:* `-fmacro-prefix-map` for `__FILE__`, a fixed
  `CMAKE_INSTALL_PREFIX` (SWI-Prolog compiles it in; nothing is installed),
  and `SOURCE_DATE_EPOCH` from the pinned commit, for the build date.
- *The `.js`:* the profile link writes to a relative path, because Emscripten's
  file packager copies that path into the file.
- *The state:* `build/state-neutral.py` replaces the paths in the finished
  state with `/swipl-build/...` and `/crosswordsmith/...`, and zeroes the file
  times. It edits SWI-Prolog's binary format, so it fails the build on anything
  it does not recognise. `state-replay.mjs` compares the result with an
  unedited state.
- *Prolog build steps:* they run under `stable_node` (`build/stable-env.sh`),
  because SWI-Prolog saves traces of `HOME`, the language and a start in `/`.
  Its boot file and library `.qlf` files are rebuilt from scratch every time:
  an incremental rebuild can order their tables differently.

Step 6 fails the build if a published file contains the path of the
SWI-Prolog source, this repository, `WASM_HOME` or the home folder. It cannot
see other differences, so **after a pin bump** also build in a second folder
and compare the `buildId` in the two `build-manifest.json` files:

```bash
git worktree add /some/other/folder
SWIPL_SRC=/some/other/swipl-devel /some/other/folder/wasm/build/build-wasm.sh
```

If `state-neutral.py` fails after a bump, compare the format in its header
with `src/pl-qlf.c`. Build in a folder with a plain ASCII path. SWI-Prolog's
version string comes from `git describe`, so its checkout needs its tags.

**The crosswordsmith-web profile (payload plan Phases 2+3):** what ships is
NOT SWI's default full-library, 13-package image.

- *Packages (Phase 3):* the tree is configured with
  `-DSWIPL_PACKAGE_LIST="clib;json;http"` (pins.sh `$WASM_PACKAGE_LIST`;
  cmake auto-adds sgml as a clib/http dependency). http exists only so
  `library_qlf` can compile core `library/dom.pl`; its code never ships.
- *Foreign extensions (Phase 3):* step 2.6 compiles a variant `pl-load.c.o`
  from a `static_packages.h` generated off pins.sh `$WASM_STATIC_EXTENSIONS`
  (uri, readutil, sha4pl, json — the only plugins the preloaded library actually
  loads), lists it ahead of `libswipl.a` in the replayed link (so the full
  registry member is never pulled), and drops the other eight plugin archives
  (sgml2pl, http_stream, hashstream, md54pl, crypt, memfile, files,
  prolog_stream) from the link — at the 10.1.10 pin, `swipl-web.wasm` dropped
  from ~2.2 MB to ~1.40 MB raw (~445 KB brotli). At the 11.1.0 pin the
  profile image grew to ~1.63 MB raw (~508 KB brotli), all upstream engine
  code. At the 11.1.1 pin it was ~1.39 MB raw (~476 KB brotli), because
  upstream now compiles the WASM engine with `-Os` and without fused VM
  instructions; the current 11.1.2 pin is the same size (~477 KB brotli;
  `wasm/test/payload-baseline.json` has the exact sizes). The node-side `swipl.js` keeps every plugin
  (library qlfmake + value goldens need them).
- *Symbol map:* the replayed link always carries `--emit-symbol-map`
  (step 2.6d). `swipl-web.js.symbols` gives the split its function names, and
  each half gets its own map (`<file>.symbols`, plus a copy named after the
  wasm's hash). The release wasm itself still has no name
  section. The flag is not neutral for the wasm bytes: emcc keeps names
  through its wasm-opt passes so it can write the map, and that changes
  function order and minified import/export names (same section sizes and
  function bodies; brotli +214 B at the 11.1.2 pin).
- *Preload (Phase 2):* the same step assembles the tracked keep-list
  `wasm/build/preload-profile.txt` (26 files since the 11.1.2 pin, ~260 KB raw: boot + the exact
  library closure the browser qlf and `library(wasm)` reach) into a clean
  staging dir for the replayed link — `swipl-web.data` drops from ~1.8 MB to
  ~204 KB raw at the 11.1.2 pin with the trimmed autoload index below (~216 KB
  before it; ~207 KB at 11.1.1, ~204 KB at 11.1.0, ~197 KB
  at 10.1.10), LZ4-packed; see *`.data` packing* below for today's figures.
- *Autoload index:* the same step trims the image's autoload `INDEX.pl` files
  (`library/`, `library/ext/clib/`, `library/ext/json/`) to the entries whose
  target the image ships (`wasm/build/trim-autoload-index.py`): 264 of 1,065
  entries, ~51 KB to ~11 KB at the 11.1.2 pin. SWI reads the index as Prolog
  source at the first autoload of every start-up (the `runtime` mark; ~17 ms
  of it instrumented). A dropped entry could never load in the image anyway;
  every other entry is kept, so autoloading resolves exactly as before (the
  script re-checks that, all-or-nothing per target). `autoload_closure.pl`
  (first step of the battery) walks every call in the app's modules and the
  shipped libraries under the wasm node swipl with the full index and fails if
  an app autoload would resolve to a library the image does not ship.
- *Saved state:* the browser boots from `crosswordsmith.prc` (step 4b,
  `build/make-state.sh`), which carries boot, `library(wasm)` and every
  library the app loads, so the `.data` is linked from a pruned tree,
  `wasm-preload-crosswordsmith-web-data`: only `ABI` and the three trimmed
  `INDEX.pl` files (lazy autoloads resolve through them to modules already in
  the state; without them they fail). The full preload tree stays the home the
  state is saved from. `make-state.sh` smoke-tests the state against the
  pruned tree, and `value_golden.sh` replays every request through it.
- *Lean state:* `make-state.sh` saves with the pinned `library/qsave.pl`
  patched by `build/qsave-lean.patch` (applied with `patch --fuzz=0`, so a
  pin bump that moves its context fails the build) and `obfuscate(true)`
  with a no-op identifier hook (no renaming). That leaves out about 21% of
  the raw state at the 11.1.2 pin (−35 KB brotli-11): clause line/file
  info, `nodebug` directives the qlf predicate header or the C core already
  carry, `$predefine_foreign` for C builtins, qsave and `library(zip)`
  except the two restore hooks the state's directives call, and five
  multifile stub modules nothing uses. Only `clause_property/2` file/line
  and debugger listings lose anything; error envelopes are built from
  `error(Formal, Context)`. After saving, `make-state.sh` checks that those
  modules are gone, the restore hooks present, and app clauses carry no
  source position, so an unpatched qsave fails the build instead of
  silently shipping a full-size state.
- *Trimmed state:* the same save leaves out predicates nothing in the
  browser build can call: SWI library ones listed in `build/state-drop.txt`,
  and the app's own CLI-only code (file loading, reports), found by the same
  proof but not listed, so refactoring the app never touches the list. At the
  11.1.2 pin that is 294 + 152 predicates, −48 KB raw / −15 KB brotli-11,
  and about −15 ms of readiness on a cold, emulated 4G load.
  `build/state-trim.pl` proves it at every save, from the clauses being
  saved: any predicate named anywhere in reachable code, SWI's C sources,
  `swipl-web.js`, `prolog.js`, the worker or the SDK is kept, as is every
  hook and `:- public` predicate and all of `library(wasm)`. The rule is what
  no verb can reach, never what one consumer skips. The build fails, and
  the previous `crosswordsmith.prc` stays, if a listed predicate is reachable
  or not in the pinned SWI, if the self-test prints anything extra or does not
  halt, or if `build/state-replay.mjs` (every verb, lint profile, export form,
  error kind and stack exhaustion, through the shipped `swipl-web.js`) finds
  any difference from an untrimmed state of the same save.
  - *When it fails on the list* (an SWI pin bump, or app code that starts
    using a listed predicate): run `make-state.sh --update-drop` with the
    usual arguments and review the diff of `state-drop.txt`. Removed lines are
    always safe; for an added line, check that no code builds that name at
    run time (the one thing the scan cannot see).
  - *A call to a left-out predicate* throws an existence error: of the
    procedure, or, when the autoload index names it, of the library file
    (`source_sink ... library/lists`). Dispatch turns that into an `internal`
    error envelope, but a caller that catches everything, such as
    `catch(G, _, fail)`, would hide it. The replay therefore also compares
    every undefined call, seen by SWI's `user:exception/3` hook before any
    `catch/3`.
- *Split wasm:* step 4c (`build/split-wasm.py`, Binaryen's `wasm-split`) keeps
  the functions listed in `build/split-upfront.txt` in `swipl-web.wasm` and
  moves the rest to `swipl-web.deferred.wasm`. At the
  11.1.2 pin that turns a 448,750 B download (brotli-11) into 313,788 B up
  front and 164,647 B later. The list is
  what the requests in `build/engine-requests.mjs` ran (every verb, lint
  profile, export form and error kind, stack exhaustion, many scripts, sizes and
  dictionaries), each on a fresh engine and in shuffled runs, under a clock and
  garbage-collection settings that also bring out the rarely needed paths. Add
  requests there when ordinary use turns out to need the deferred file; never
  tune it to one consumer. The build fails if
  - the engine's functions are not the ones the list was made for (pin bump,
    toolchain or link change): run
    `python3 -I wasm/build/split-wasm.py --update-upfront ENGINE_DIR wasm/client`
    (ENGINE_DIR: `$SWIPL_SRC/build.wasm/src/profile-crosswordsmith-web`; about
    four minutes) and review the diff of the list;
  - the two files do not share one function table;
  - the interpreter loop has more locals than in the linked wasm. Binaryen's
    reading and writing adds over 100, which slows its compilation at every
    start; a cleanup pass folds them again;
  - the split engine answers any of those requests (less a few slow ones)
    differently from the linked one, or needs the deferred file for it.
- *In-memory boot:* the worker does not write the state to MEMFS and boot
  it with `-x`: just before `PL_initialise` it copies the bytes into the
  wasm heap and presets them with `PL_set_resource_db_mem` (never freed: the
  archive stays open on them). A `-x` file is read through SWI's stream
  layer byte by byte; from memory, zip reads are `memcpy` (about −7 ms of
  `PL_initialise` at 1× in node). With a runtime-class state preset,
  `PL_initialise` skips command-line parsing, so the state's own saved
  options apply (it is quiet without `-q`). An invalid state throws there,
  which rejects `SWIPL()` (Emscripten 6's `run()` is async and awaited by
  it), so `init()` rejects with `crosswordsmith.prc is not a valid saved
  state` and no unhandled rejection (`error_probe`: `corrupt-asset:state`).
- *`.data` packing:* the same step stores the staged `boot.prc` uncompressed
  with fixed zip timestamps, and the replayed link drops `-s LZ4=1`. Both
  pre-compressions defeated the transfer compression: at the 11.1.2 pin
  `swipl-web.data` is ~368 KB raw but ~137 KB brotli-11 (was ~204 KB raw /
  ~172 KB brotli), and `swipl-web.js` loses the LZ4 decoder (~35 → ~32 KB
  brotli). No JS LZ4 decode on reads and no zlib inflate of `boot.prc` at
  start-up either. Serve the `.data` compressed (it is the HTTP layer's job
  now); the fixed timestamp also removes `boot.prc`'s per-reconfigure zip
  timestamp from the `.data` bytes.
- *Link-time stubs:* the replayed link also lists `build/web-stubs.c`
  (compiled with `pl-load.c`'s exact flags) ahead of `libswipl.a`. Its
  definitions shadow archive members the browser never reaches, so the linker
  never pulls them:
  - zip *writing*: zlib `deflate`/`trees` and minizip `zip.c`. The browser
    only reads zips (`boot.prc`); qsave and `zip_open(write)` never run there.
  - the `bisim` (term_factorized/3, term_minimal/2, …) and `tai`
    (format_time/3,4, stamp_date_time/3, date_time_stamp/2) foreign
    predicates, plus the libc time code only they used. Their tables stay
    **identical** in name, arity and flags, because the ABI string checked
    at boot hashes them; every entry points at one stub that raises
    `resource_error(predicate_not_in_web_build)`. `variant_sha1/2` of a
    *cyclic* term raises the same error (its canonical-form helper lives in
    bisim). No app code or shipped library calls any of them.

  The stubs include the pinned headers, so a prototype drift is a compile
  error. Step 2.6 also fails if a table no longer matches the pinned
  `PRED_DEF`s, on any wasm-ld "signature mismatch" (which would link a
  trapping stub), or if a shadowed member's code is still in the symbol map.
  The same link trims `EXPORTED_FUNCTIONS` to the exports `prolog.js`, the
  worker and the SDK name (generated from those files at every build, about
  72 of SWI's 231: each export is a dead-code root), and adds `-Oz` to the
  link only: wasm-opt and libc's size-optimised variant, with the objects
  still compiled at `-Os`. Together, at the 11.1.2 pin: `swipl-web.wasm`
  about −29 KB brotli-11 (−36 KB at brotli q4), and `swipl-web.js` about
  −2 KB.

- *Stack memory:* the same link lists `build/web-alloc.c`, which compiles the
  pinned `pl-alloc.c` with its stacks in `malloc()` memory instead of `mmap()`
  regions. SWI shrinks a mapped stack by unmapping its tail, which Emscripten
  does not support, and the stack was then never freed: each large fill lost
  256 MB, and the eighth in one worker failed. The file also replaces SWI's
  `tmp_free()`, which passes `free()` the wrong address on 32-bit targets
  without `mmap()`. Step 2.6 fails if either SWI version is still linked, and
  `test/stack_free.mjs` checks that memory stays flat. The cost is about 55 ms
  (6%) and 66 MB on a 50,000-word 13x13 fill, whose stacks now really shrink
  and have to grow again; other workloads are within 1-4% either way, and the
  peak of a 173,000-word fill falls from about 720 to 500 MB.

  Both problems are fixed upstream, after 11.1.2: the leak in `78d718c41`
  ([#1685](https://github.com/SWI-Prolog/swipl-devel/issues/1685)) and
  `tmp_free()` in `1194ebb48`. Once the SWI pin includes both, choose between
  (measure first):
  - **SWI's own `pl-alloc.c`:** `web-alloc.c` and its link checks go. In a
    test build with the same leak fix, the 50,000-word fill lost its 6% and
    66 MB, but a 173,000-word fill peaked at 718 MB, not 496 MB.
  - **`malloc()` stacks, for the lower peak:** `web-alloc.c` stays, without its
    own `tmp_free()` and `stack_free()`.

- *Garbage collection:* the same link lists a copy of the pinned `pl-gc.c` with
  `build/gc-space.patch` applied. SWI reserved too little local stack for a
  collection, so with just the wrong amount free it corrupted memory: the
  request failed with `memory access out of bounds`, or never answered. It was
  rare, and which requests hit it changed with every build. Reported with this fix as
  [#1693](https://github.com/SWI-Prolog/swipl-devel/issues/1693); drop the patch
  and its part of step 2.6 once the pin has it (`patch --fuzz=0` fails the build
  then). `test/gc_space.mjs` checks 2,001 sizes. A native `swipl` 11.1.2 has the
  same bug, where it stops the process with `Assertion failed: t`; we can't fix
  that from here.

The pinned SWI tree is never patched and its own `wasm-preload/` staging is
never touched (its files are ninja outputs — in-place pruning would be
silently reverted mid-graph); the link/compile commands are extracted from
ninja per build, not hand-maintained. A profile entry missing from the
staging tree fails the build; a library missing from the profile fails the
battery (`headless.mjs` fails on any Prolog `ERROR:`/`Warning:` or `source_sink`
line in the page logs; before 2026-12-19 it only printed them, which let 11.1.2's
new `aggregate` → `apply_macros` dependency through); a foreign extension
missing from the keep-list fails loudly at load (`use_foreign_library`
existence error). `build-manifest.json` records `profile`
{name, packageList, staticExtensions, preload{manifestSha256, files}};
`run_all.sh` stages the profile image automatically when the build tree
carries one. **Cold runner:** when `$SWIPL_SRC` is absent it clones swipl-devel at
the pin and inits the WASM submodules itself (`SWIPL_REPO_URL` overrides the
remote), so a standalone CI box needs no pre-existing checkout. Overridable via
env: `WASM_HOME`, `SWIPL_SRC`, `SWIPL_ALLOW_CHECKOUT=1` (let the script
`git checkout` the pin + sync the WASM submodules on a shared tree),
`SWIPL_ALLOW_DIRTY=1` (build despite a dirty `swipl-devel` working tree — the
escape hatch for intentional local hacking; otherwise the build refuses to
compile modified sources). The prose rationale (emsdk 6.0.1 pin, no native
friend, qlf word-size, cmake-4.2.x noise) lives in the deployment plan §2 — the
script is the executable record of it. Every pin lives in `wasm/build/pins.sh`
(one source of truth); the supply-chain guards live in
`wasm/build/verify-pin.sh` (sourced by the build script; see the hardening
plan for the rationale).

> **Bumping `SWIPL_COMMIT`: start from an empty build tree.** Delete
> `$SWIPL_SRC/build.wasm` before rebuilding at a new pin. A tree that has ever
> held a wider package set keeps those packages' outputs under
> `build.wasm/packages/` and `build.wasm/home/library/ext/`, and SWI's
> `library_qlf` step recompiles whatever it finds there. Since SWI 11 judges a
> `.qlf` out of date by content rather than timestamp (upstream `b5da82604`),
> those stale libraries get rebuilt and fail with `foreign_extension
> 'pcre4pl' does not exist` (and likewise `zlib4pl`, `turtle`, …). After a good
> build, `ls $SWIPL_SRC/build.wasm/packages` shows only clib, http, json, sgml
> and `swipl.home`. emsdk and zlib are staged in `$WASM_HOME`, so deleting the
> build tree doesn't affect them.

> **Why the app `.qlf` must be wasm-produced:** QLF is word-size-specific. The
> file the browser loads must come from the *wasm* build's own swipl (run under
> node), **not** native `swipl` — a native x86-64 qlf encodes 64-bit VM
> variants/offsets and would load-and-misbehave under wasm32 (the load check is
> version+VM-signature only, both word-size-independent). `build-wasm.sh` step 4
> does this correctly; `include(user)` folds all project modules into one
> self-contained file (verified: it loads with no source tree reachable).

## Run

Serve the `wasm/` tree over HTTP (`sdk/` and `client/` are siblings, and the
worker + `.wasm`/`.data` need real URLs). `client/worker.js` must exist: the
build and `make test-wasm` generate it, and after editing `worker.src.js`
`wasm/build/stamp-manifest.sh` (~1s) regenerates it:

```bash
( cd wasm && python3 -m http.server 8080 )
# open http://localhost:8080/client/harness.html
```

Single-threaded build ⇒ **no COOP/COEP headers required.** Caveat: some stdlib
`http.server` versions don't send `Content-Type: application/wasm`; SWI's loader
uses streaming instantiate, so if the browser complains, serve with something
that sets it (e.g. `npx serve`).

## Loading it fast (for consumers)

The defaults work without any of this. In rough order of value:

1. **Set content types.** Serve `.wasm` as `application/wasm`; anything else
   disables streaming compilation. That includes the deferred one. Serve `.data` and `.prc` as
   `application/octet-stream`.
2. **Cache by name.** Serve the content-hashed files as
   `Cache-Control: public, max-age=31536000, immutable`, and `worker.js` and
   `build-manifest.json` as `no-cache`. Better still, read the hashed worker's
   name from the manifest's `worker` record at build time, pass it as
   `workerUrl`, and serve it immutable too: that saves a revalidation request
   at every engine start.
3. **Compress the `.wasm` and `.prc`.** Together they are most of the download.
   Check that they arrive compressed: hosts often skip
   `application/octet-stream`, and compress on the fly at a low level.
   Pre-built brotli 11 files, sent with `Content-Encoding: br` and
   `Vary: Accept-Encoding`, are noticeably smaller.
4. **Start the downloads early**, if the engine is needed as soon as the page
   opens. An inline script in `<head>` can `fetch()` the files in the manifest's
   `artifacts` record before the page's own scripts load, with
   `priority: "high"` for the `.wasm` and `swipl-web.js`. Read each body to the
   end. The worker's own requests then join those downloads or hit the cache,
   which relies on step 2. Leave out artifacts marked `"deferred": true`: the
   worker loads those later, and an early download of them delays the start.
   Skip it on repeat visits, where it competes with the
   worker's cache reads. Don't do it if most visitors never use the engine.
5. **Pick a spare policy.** `eager` (the default) and `idle` keep a second
   engine ready, so work resumes quickly after a cancel. `lazy` avoids that
   engine's CPU and memory on pages that rarely cancel.

One consumer, ned.sh, measured these on its own page (one small arrange at page
load, emulated 4G, cold cache): step 4 saved about 150 ms and pre-built brotli
about 115 ms; an immutable worker saved about 64 ms on warm loads. With no
throttling, steps 3 and 4 made no measurable difference. Treat these as
examples: the gains depend on the host, the network and when the page needs the
engine.

## Test

**One command** — from a checkout with the swipl-devel wasm build tree present
(built per `wasm/build/build-wasm.sh`; override `WASM_BUILD`/`WASM_SWIPL`):

```bash
make test-wasm                            # stage artifacts + run the full wasm battery
make test-wasm WASM_TEST_ARGS=--yield     # + the ~60s gate #1 responsiveness/cancel probe
```

`wasm/test/run_all.sh` copies `swipl-web.{js,data}` into `client/`,
re-qcompiles `crosswordsmith.qlf` **with the WASM node swipl** (see "Why the
app `.qlf` must be wasm-produced" above) and re-saves the state
`crosswordsmith.prc` from it (`build/make-state.sh`), and splits the `.wasm`
(`build/split-wasm.py`, which needs emsdk's Binaryen: `WASM_HOME` or
`BINARYEN_BIN`) — each skipped when nothing changed —
then runs the value golden, the type lock, and the headless-Chrome probes
behind a self-managed static server on a free port, aggregating exit codes
(any failing step ⇒ non-zero). One-time prereq — install the pinned test
toolchain from the **committed lockfile** (`npm ci`, reproducible; Playwright
is pinned exact). The tests drive **system Chrome** (Playwright
`channel:'chrome'`), so skip the browser download:

```bash
( cd wasm/test && PLAYWRIGHT_SKIP_BROWSER_DOWNLOAD=1 npm ci )
```

The same battery layer by layer, cheapest first — useful when bisecting a
failure:

**Native (no build, no browser)** — the dispatch spine itself is plunit-locked
in `tests/browser.plt` (envelope fuzz, determinism/reset, edge matrix, value
parity vs the committed CLI goldens, CLI resolver parity): part of `make test`.
Plus a quick self-test of the client load root:

```bash
swipl -g browser_selftest -t halt wasm/client/solve_browser.pl
# dispatch OK: status success, gridLength=5, 5 placed words
```

**WASM value golden + same-instance determinism (node, no browser)** — the
same requests through `browser_dispatch/3` under the REAL wasm VM must
deep-equal the CLI's output (DEC-8: value-equality after parse, not bytes;
covers seedless / `seed:42` / the `max` crop / strict / best-effort / lint /
both export formats, all through ONE reused instance so the per-request reset
is proven under wasm):

```bash
wasm/test/value_golden.sh          # WASM_SWIPL=… to point at the build tree
```

**Autoload closure (node, no browser)** — every autoload the app's code can
make (all call sites, not only the executed paths) resolves to a library the
image ships, so it still resolves through the trimmed index; shipped-library
autoloads are listed for the record:

```bash
node $WASM_SWIPL wasm/test/autoload_closure.pl -- \
     wasm/client/solve_browser.pl wasm/build/preload-profile.txt
```

Finding (2026-07-06): **the VM RNG is not portable — so the engine owns its
PRNG.** `set_random(seed(N))` seeds GMP's RNG natively but SWI's builtin RNG
under the `USE_GMP=OFF` wasm build — the same seed drew a different sequence,
making seeded layouts diverge CLI vs browser. Fixed by replacing the seeded
path's RNG with a module-owned portable splitmix64 (`core.pl`; known-answer
locked in `tests/arrange.plt`): the same seed now reproduces the same layout
on every build, and the harness deep-equals wasm seed:42 against the CLI
alongside determinism, perturbation, and provenance checks.

**Type drift lock** — the committed goldens must structurally satisfy the
hand-written `Layout` type (DEC-5):

```bash
node wasm/test/golden_type_check.mjs
```

**Stack memory** — eight large requests on one engine under node; WASM memory
must stop growing (it guards `build/web-alloc.c`):

```bash
node wasm/test/stack_free.mjs
```

**Garbage collection** — a small program at 2,001 stack sizes under node, some
of which corrupt memory without `build/gc-space.patch`:

```bash
node wasm/test/gc_space.mjs
```

**Headless browser (SDK end-to-end)** — drives `client/harness.html` through
the real facade: smoke render, envelope echo + typed validation, seed
determinism, overlapping-call concurrency (id routing), queued + in-flight
cancel (CancelledError + warm-spare recovery), arrange/fill → lint → export
composition, engine-sourced capabilities. Needs the server above running:

```bash
node wasm/test/headless.mjs
node wasm/test/probe.mjs        # low-level load/json diagnostic (run first if things break)
```

**Worker-level unhappy paths** — envelope taxonomy under the real wasm build,
fresh worker per case + same-worker liveness after:

```bash
node wasm/test/error_probe.mjs
# PASS validation:bad-seed         — typed validation envelope; worker survives
# PASS failure:infeasible-strict   — {status:failure, reason:unplaceable_words}
# PASS heavy-default-completes     — 36-word search under the 256MB cap → 36 words
# PASS heavy-capped-recoverable    — 300KB cap → {error.type:resource_exhausted}
#      (the cap is derived from a measured ~1MB search peak — see the
#       HEAVY_STACK_CAP comment in error_probe.mjs)
```

**Split wasm** — `split_guards.py` checks the staged pair and proves that the
build's guards fail on what they are for (no locals cleanup, two function
tables, a list made for another engine). `split_probe.mjs` compares inputs the
profile does not have with the whole engine, then drives the deferred file in
Chrome: an early request that needs it, the idle wait, a slow download, one
that is missing, dropped, truncated, stalled or the wrong file (raw worker and SDK), cancelling,
the spare engine, and a strict CSP under a sub-path:

```bash
E=~/src/swipl-devel/build.wasm/src/profile-crosswordsmith-web
python3 -I wasm/test/split_guards.py $E wasm/client
ENGINE_SRC=$E node wasm/test/split_probe.mjs
```

**Inference-count parity (gate #2)** — tests whether the current pinned native
and WASM runtimes give the ratchet the same inference counts. Run the ladder
under both VMs and diff. This is an empirical gate to rerun after runtime
changes, not a general portability assumption:

```bash
swipl -q                                wasm/test/inference_parity.pl -- --heavy > /tmp/nat.csv  2>/dev/null
node ~/src/swipl-devel/build.wasm/src/swipl.js -q wasm/test/inference_parity.pl -- --heavy > /tmp/wasm.csv 2>/dev/null
diff /tmp/nat.csv /tmp/wasm.csv && echo "parity OK"     # (drop --heavy for just the 7 core rungs)
```

*Since the default improves its layouts (2026-12-28), WASM counts are 0.8-2%
lower. Compiling our arithmetic in line changed both by the same amount and left
the gap as it was. The layouts are the same: the limits inside the
engine count steps and nodes, not inferences (docs/experiments.md, A-F4). What
follows was measured before that.*

*Status at the 11.1.2 pin (`abff34da4`, 2026-12-19; unchanged from the 11.1.1
pin `2ecdb58d4`, 2026-12-13, and the 11.1.0 pin `6429d4aca`, 2026-11-28): near,
not exact.* All 14 rungs place the same
layouts, but WASM counts run 58–566 inferences lower per rung (≤0.3% on the
smallest rung, <0.03% on the heavy ones). The per-rung offsets are identical at
all three pins, so each upgrade shifted native and WASM counts equally. The cause is in
SWI's library precompilation, not in crosswordsmith: the WASM build's
library `.qlf` files inline arithmetic (`lists:sum_list/3` compiles `is/2` to
`a_*` VM instructions), while the native build's do not (`i_call((is)/2)`,
one counted inference per call). Under 10.1.10 every rung was byte-identical.
Until upstream behaviour converges, native counts are a close proxy for WASM
but not an exact one, so don't use them for exact WASM claims.

**Payload/request/startup benchmark (payload plan Phase 0)** — sizes every
shipped artifact (raw / gzip‑9 / brotli‑11), counts actual cold requests per
scenario ({SDK eager spare, raw single worker} × {no cache headers, immutable})
through a cache-aware counting server, and times fresh-Chrome-per-sample engine
readiness + first arrange. The committed machine-readable baseline is
`wasm/test/payload-baseline.json`; wall-clock is reporting-only (variance not
yet characterised — plan §4), only deterministic artifact sizes gate:

```bash
make bench-wasm-payload                 # full report (needs staged+stamped client/)
make bench-wasm-payload-record         # rewrite the committed baseline (review the diff)
make bench-wasm-payload-check          # deterministic size gate vs the baseline (no browser)
```

**Workload benchmark** — solving speed across different kinds of use, rather
than first load: a 5-word and a 36-word arrange, a 13x13 and a 17x17 dictionary
fill (50k words), a 13x13 fill from a 173k-word list, a lint, and ten different seeded arranges on one
engine. Every sample is a fresh Chrome and worker. Given two or more client
directories it interleaves them, compares each with the first, and fails if
their results differ. Reporting-only; it refuses to run on battery, and (like
the payload benchmark) waits before each sample until the load average is 2 or less:

```bash
make bench-wasm-workloads                                  # the staged client/
make bench-wasm-workloads BENCH_ARGS="--samples 10 OLD_CLIENT_DIR wasm/client"
```

**Spare-worker policies (payload plan Phase 5)** — for each `sparePolicy`
(`eager` | `idle` | `lazy`): worker census via Playwright's `page.workers()`,
prompt `CancelledError` on an in-flight abort, queued work proceeding, lazy's
zero-worker drain + cold-boot-on-demand, dispose, and option validation. Runs
in the battery; standalone: `node wasm/test/spare_policy_probe.mjs`. Measured
on the reference desktop (probe `info` lines): abort→next-result recovery
**~9ms** with a warmed spare (eager/idle) vs **~81ms** cold (lazy; a from-idle
first request cold-boots in ~116ms); the abort itself rejects in <1ms under
every policy. `eager` stays the default — `idle` matches it after the first
response (the spare just warms off the critical path); pick `lazy` only where
an idle second worker costs more than ~100ms of post-cancel latency. `eager`
spawns its spare when the active worker reports `warmed` (still inside
`create()`, which resolves after the capabilities round trip), not alongside
it: two engines booting at once contend for CPU and delayed the active one's
readiness (~18 ms on the reference desktop, more on low-core devices). A cancel
in the first ~100 ms after `create()` can therefore find the spare still
warming.

**Large-search responsiveness + cancel (gate #1)** — a large
search in headless Chrome: completes, page stays responsive, `terminate()`
cancels promptly. Needs the server running:

```bash
node wasm/test/yield_probe.mjs
```

Finding: the **Worker boundary** (not the heartbeat) is what keeps the UI
responsive, and `worker.terminate()` is the only working cancel — so the
heartbeat is not load-bearing (kept at 50000, a few-% throughput tax, no UX
cost). Full write-up in the deployment plan §7 gate #1.

Finding (folded into `worker.js`): the stack cap **must be set inside the
`forEach` goal**. A `{engine:true}` search engine does *not* inherit the
parent's `stack_limit` (defaults to 1GB) — so an init-time cap never constrains
the search. Prepended to the query, an over-budget search throws a recoverable
`resource_error(stack)` → a `resource_exhausted` envelope (worker keeps
working) instead of a heap-growth tab abort.

## Browser gotchas (fixed in `client/worker.js` + the Prolog spine)

None of these show up under `node` — they are specific to the browser **Worker**:

1. **`self.window = self`** before `importScripts("./swipl-web.js")`. SWI's wasm
   URL helpers reach for `window` (absent in a Worker) → `window is not defined`
   and `consult` fails.
2. **Absolute URL for the qlf** (`new URL("./crosswordsmith.qlf",
   self.location.href).href`) — no `window` ⇒ SWI has no base URL ⇒ a relative
   path 404s. (Since payload plan Phase 4 the worker fetches that URL itself
   into MEMFS and consults the local file, but the resolution rule stands.)
3. **JSON in, not a query binding.** The JS→Prolog binding turns JS strings into
   Prolog **atoms**, so a clue's `answer` fails core's `string` check; and Prolog
   `null`/`true`/`false` return as the JS *strings* `"null"`/`"true"`/`"false"`.
   The worker sends `JSON.stringify(request)`; `browser_dispatch/3` parses it
   with `json_read_dict` and returns the envelope as one JSON **atom**.

Expected non-fatal noise: a single unnamed 404 — headless Chrome probing
`/favicon.ico`. The historic `crosswordsmith.<hash>.qlf … net::ERR_ABORTED`
line per worker went away when the worker switched to one explicit
`fetch` + MEMFS write + local consult (payload plan Phase 4; SWI's
`Prolog.consult(URL)` issued a probe request it then aborted, and its real
fetch bypassed the HTTP cache — a new `ERR_ABORTED` here is a regression). The historic
`source_sink library(http/json) does not exist` warnings went away with the
browser-specific load root (payload plan Phase 1); qlf-load noise citing a
`.pl` source location is a REGRESSION signal now — the locations are baked-in
provenance, and a qlf-embedded directive that probes the filesystem at load
time becomes a 404'd URL fetch + error line in the browser (see the
atom_concat comment in `solve_browser.pl`).

## Scope / open items (strategy §8)

- The four-verb surface is complete. Browser `fill` deliberately consumes
  dictionary text supplied by the app; bundling a lexicon or adding a reusable
  prebuilt-index carrier remains a separate payload/product decision, not a
  missing engine verb.
- npm packaging (asset-copy step, dual exports map) is deferred: the SDK is
  consumed in-repo (OQ-1 decision 2026-07-06). The OQ-5 publish blockers are
  now in place (provenance manifest + hashed names, cold-runner build,
  committed lockfile — supply-chain Batch 2); the licensing notice
  `wasm/THIRD_PARTY_NOTICES.md` carries the verbatim texts verified against
  the pins and ships inside `client/` (OQ-6 closed 2026-07-13).
- The JS↔qlf version assert / honoured-params echo (OQ-7) lands with
  version-stamped asset paths at packaging time (`build-manifest.json` now
  provides the stamped paths + qlf hash to assert against).
