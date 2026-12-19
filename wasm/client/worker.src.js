// worker.js (source: worker.src.js) - the crosswordsmith engine Worker: one
// SWI-Prolog WASM instance, off the main thread, speaking the v1 envelope RPC
// (wasm-sdk-strategy §3-§5).
// The SDK facade (wasm/sdk/crosswordsmith.mjs) is its only intended client.
//
// Message protocol:
//   { type:"ping", id }  -> { type:"pong", id }     idle liveness probe (a
//        running solve does NOT service messages — gate #1 — so a mid-search
//        ping queues until the solve finishes)
//   { type:"warm" }      -> { type:"warmed", timing }   pre-load SWIPL + the
//        qlf now (the ~2MB wasm fetch + instantiate + qlf load) so a later
//        request on this worker skips that cost; init() is memoized. timing =
//        { timeOrigin, marks: { start: ms, "engine-js": ms, … } } — profiling
//        data only (see startupTiming); the facade ignores it
//   { type:"request", request:{v,id,verb,params,meta?}, stackLimit?, heartbeat? }
//       -> { type:"response", id, envelope }
//
// The envelope is browser_dispatch/3's discriminated JSON (status: success |
// failure | error), JSON.parse'd here. Every request gets EXACTLY ONE
// response; transport-level disasters (init failure, an escaped throw, a
// failed dispatch) are synthesized as {status:"error", error:{type:"internal"}}
// so the facade has a single reply path. Cancellation is worker.terminate()
// from the facade — a yield-free CPU-bound DFS cannot be interrupted
// cooperatively (gate #1: the heartbeat never drains this worker's message
// queue) — and a terminated worker posts nothing, so "cancelled" is a
// facade-side rejection type, never a wire envelope (strategy §4.2/§5.2).
//
// Requires, sitting next to this file: swipl-web.js / swipl-web.wasm /
// swipl-web.data (built with `ninja swipl-web`) and crosswordsmith.qlf (the
// qcompiled app - see wasm/README.md) — under the content-hashed names
// stamped into ASSET_NAMES below, or the plain names when unstamped.
//
// This is worker.src.js, the SOURCE. The deployable worker.js next to it is
// generated from it by wasm/build/stamp-manifest.sh (build-wasm.sh step 5,
// run_all.sh step 2.5); edit this file, not worker.js.

// Start-up phase marks ("xws:<phase>", each the END of its phase), returned
// in the warmed reply (startupTiming below) and visible on this worker's
// thread in a Chrome trace. Profiling-only: every hook just observes. This
// first one is the script's first statement, so the gap from the worker's
// timeOrigin (its creation) is the worker.js fetch + parse.
performance.mark("xws:start");

// SWI's WASM URL helpers (e.g. prolog.url_properties, used by consult(URL))
// reach for a browser `window`, which does not exist inside a Worker — without
// this shim they throw "window is not defined" and the consult 404s/fails.
// A Worker's global (self === globalThis) stands in fine: window.location then
// resolves to this worker's URL. Must run BEFORE importScripts.
self.window = self;

// Content-hashed asset names (swipl-web.<sha256:12>.js …), filled in when
// wasm/build/stamp-manifest.sh writes the deployable worker.js from this
// source (worker.src.js): the hashed names mean a CDN redeploy can never pair
// a new js with a long-cached stale wasm/data/qlf. They are stamped in rather
// than fetched: reading them from build-manifest.json cost a synchronous XHR,
// one serial request before importScripts on every worker start. (A dedicated
// worker MAY call importScripts later, e.g. after an async fetch, but stamping
// needs no request at all.) build-manifest.json is still written and shipped,
// as provenance only; nothing fetches it. null = an unstamped copy (a
// hand-staged dev dir): use the unhashed names. stamp-manifest.sh replaces
// this exact line, so keep it on one line and keep its spelling.
const ASSET_NAMES = null;
function assetName(name) {
  return (ASSET_NAMES && ASSET_NAMES[name]) || name;
}

// Start the engine .wasm download AND its compilation now, so both
// overlap importScripts(swipl-web.js) below (compilation runs off this thread,
// so it proceeds even while importScripts blocks). Emscripten would only
// start them once SWIPL() runs, after the js is loaded. compileStreaming
// keeps streaming compilation: the module compiles as the bytes arrive.
// init()'s instantiateWasm hook then only instantiates this module. Failure
// paths:
//  - a non-2xx status -> "swipl-web.wasm fetch failed: HTTP <status>";
//  - streaming refused (e.g. not served as application/wasm) -> fall back the
//    way Emscripten does (fetch again, compile the ArrayBuffer), with a
//    console warning so the misconfiguration stays visible;
//  - a network or compile error -> that error.
// Every failure rejects init() (see wasmFailed there), never hangs it; the
// no-op catch only marks the early promise as handled (as for the .qlf below).
// Issued FIRST and at high priority: on a bandwidth-bound link the .wasm and
// swipl-web.js are the critical path, the .qlf (below, low priority) is only
// needed once the engine is up. Priority hints are ignored where unsupported.
const WASM_URL = new URL("./" + assetName("swipl-web.wasm"), self.location.href).href;
async function fetchWasm() {
  const resp = await fetch(WASM_URL, { credentials: "same-origin", priority: "high" });
  if (!resp.ok) throw new Error("swipl-web.wasm fetch failed: HTTP " + resp.status);
  return resp;
}
const WASM_MODULE = fetchWasm().then(async (resp) => {
  if (typeof WebAssembly.compileStreaming === "function") {
    try {
      return await WebAssembly.compileStreaming(resp);
    } catch (err) {
      console.warn("swipl-web.wasm streaming compile failed (" + err +
                   "); falling back to ArrayBuffer compilation");
      resp = await fetchWasm();
    }
  }
  return WebAssembly.compile(await resp.arrayBuffer());
});
WASM_MODULE.catch(() => {});

// Start the app .qlf download now too, before importScripts, so it overlaps the
// engine's start-up instead of following it (it used to start only once the
// runtime was up, one serial request at the end of start-up). init() awaits
// these bytes where it used to fetch them. The ONE explicit fetch is kept on
// purpose (payload plan Phase 4): Prolog.consult(URL) issues a probe request
// it then aborts before the real fetch, and neither hits the HTTP cache — the
// known 2-requests-per-worker / 4-per-cold-load qlf pattern. An ordinary
// fetch() is issued once and obeys normal HTTP caching, so under immutable
// headers the second worker's copy is a cache hit, not a server round trip.
// The URL is resolved ABSOLUTE against this worker (no `window` here to derive
// a base from), through the stamped hashed name (ASSET_NAMES). A failure
// (network error, or a non-2xx status) is NOT reported here: it surfaces at
// init()'s await, exactly where and as it did when the fetch lived there. The
// no-op catch below only marks the promise as handled, so an early failure
// can never fire unhandledrejection before init() gets to it. Low priority:
// it is not needed until the engine is up, so on a bandwidth-bound link it
// should not slow the .wasm and swipl-web.js downloads it overlaps.
performance.mark("xws:qlf-request");
const QLF_BYTES = fetch(
  new URL("./" + assetName("crosswordsmith.qlf"), self.location.href).href,
  { priority: "low" }
).then(async (resp) => {
  if (!resp.ok)
    throw new Error("crosswordsmith.qlf fetch failed: HTTP " + resp.status);
  return new Uint8Array(await resp.arrayBuffer());
});
QLF_BYTES.catch(() => {});

// Emscripten MODULARIZE output defines the global SWIPL after importScripts.
importScripts("./" + assetName("swipl-web.js"));
performance.mark("xws:engine-js");

let Prolog = null;
let ready = null;

function init() {
  if (ready) return ready;
  performance.mark("xws:boot");
  // Emscripten's instantiateWasm callback has no way to report failure: if the
  // early module never arrives, SWIPL() would wait forever. So init() races
  // SWIPL() against wasmFailed, which the hook below calls on any failure.
  let wasmFailed;
  const wasmFailure = new Promise((_, reject) => { wasmFailed = reject; });
  ready = Promise.race([SWIPL({
    arguments: ["-q"],
    // Resolve swipl-web.data (and anything else Emscripten loads) relative to
    // this worker, through the stamped hashed names (ASSET_NAMES).
    locateFile: (file) => new URL("./" + assetName(file), self.location.href).href,
    // Instantiate the module compiled at worker start (WASM_MODULE) instead of
    // letting Emscripten fetch + compile it now. receiveInstance is
    // Emscripten's own continuation (it wires up the exports and resolves its
    // instantiation); any failure, including one thrown by it, goes to
    // wasmFailed. Returning {} tells Emscripten the result arrives async.
    instantiateWasm: (imports, receiveInstance) => {
      WASM_MODULE
        .then(async (mod) => receiveInstance(await WebAssembly.instantiate(mod, imports), mod))
        .catch(wasmFailed);
      return {};
    },
    // Start-up phase marks (passive: they observe, never replace, Emscripten's
    // own steps). Never pass onRuntimeInitialized (SWI's pre-js overwrites
    // it), and keep the marks out of instantiateWasm (above: it does the
    // instantiation, it is not a timing hook). preRun runs once the wasm is
    // instantiated (`await createWasm(); await run()`, and run() starts with
    // preRun). It MUST be an array: the .data loader pushes its own entry
    // (runWithFS) onto Module.preRun, after ours.
    preRun: [(M) => {
      performance.mark("xws:wasm");
      // SWI's pre-js sets onRuntimeInitialized (it creates the Prolog
      // instance: PL_initialise); a caller-supplied one would be overwritten,
      // so wrap it here, after it is set and before run() calls it.
      const prologInit = M.onRuntimeInitialized;
      M.onRuntimeInitialized = function (...args) {
        performance.mark("xws:prolog-init");
        return prologInit.apply(this, args);
      };
      // That constructor runs PL_initialise (loads boot.prc) and THEN
      // use_module(library(wasm)) (+ the autoload index): split the two. Its
      // cwrap looks up Module._PL_initialise when `new Prolog` runs, after
      // preRun, so it calls this pass-through. Were that lookup ever earlier,
      // the mark would just be absent (the headless start-up check fails).
      const plInitialise = M._PL_initialise;
      M._PL_initialise = function (...args) {
        const rc = plInitialise.apply(this, args);
        performance.mark("xws:pl-initialised");
        return rc;
      };
    }],
    // The .data package is the only run dependency: added when SWIPL() starts,
    // removed once runWithFS has unpacked it into the FS, so 0 means its files
    // are in place (startupTiming keeps the first 0 if there were ever more).
    monitorRunDependencies: (n) => { if (n === 0) performance.mark("xws:data"); },
  }), wasmFailure]).then(async (module) => {
    performance.mark("xws:runtime");
    Prolog = module.prolog;
    // NB: the search's stack cap is NOT set here. Prolog stacks are heap-backed and
    // grow with the wasm heap (ALLOW_MEMORY_GROWTH), so an over-large limit lets a
    // runaway grow the heap until the browser abort()s the tab uncatchably - we want
    // a recoverable resource_error(stack) first. But the search runs in a per-request
    // {engine:true} engine that does NOT inherit this parent engine's stack_limit
    // (it defaults to 1GB - measured), so capping it here would be a no-op for the
    // search. The cap is applied INSIDE the forEach goal instead (see onmessage).
    // Load the app. This .qlf MUST be produced by a same-pointer-size (wasm/node)
    // swipl, not native x86 — see solve_browser.pl / the deployment plan doc.
    // Its bytes were requested at worker start (QLF_BYTES above); a failed
    // download throws HERE, rejecting init() as it always has. qlf-fetched =
    // the bytes are in hand (≈ runtime when the download finished first).
    const qlfBytes = await QLF_BYTES;
    performance.mark("xws:qlf-fetched");
    module.FS.writeFile("/crosswordsmith.qlf", qlfBytes);
    await Prolog.consult("/crosswordsmith.qlf");
    performance.mark("xws:qlf-loaded");
    return Prolog;
  });
  return ready;
}

// The start-up marks for profilers: mark name (minus "xws:") -> startTime on
// this worker's clock (ms since timeOrigin, the worker's creation), in the
// order they fired; the first of a repeated name wins. A consumer maps a
// mark onto the page clock as timeOrigin + mark - page timeOrigin.
function startupTiming() {
  const marks = {};
  for (const m of performance.getEntriesByType("mark")) {
    const name = m.name.startsWith("xws:") ? m.name.slice(4) : null;
    if (name !== null && !(name in marks)) marks[name] = m.startTime;
  }
  return { timeOrigin: performance.timeOrigin, marks };
}

self.onmessage = async (ev) => {
  const msg = ev.data || {};
  if (msg.type === "ping") { self.postMessage({ type: "pong", id: msg.id }); return; }
  if (msg.type === "warm") {
    await init();
    self.postMessage({ type: "warmed", timing: startupTiming() });
    return;
  }
  if (msg.type !== "request") return;

  const req = msg.request || {};
  const id = req.id ?? null;
  const verb = typeof req.verb === "string" ? req.verb : "";
  // One reply path for the facade: anything that prevented the engine from
  // producing an envelope becomes an internal-error envelope.
  const fail = (message) => self.postMessage({
    type: "response", id,
    envelope: { v: 1, id, verb, status: "error",
                error: { type: "internal", message } },
  });

  try {
    await init();

    // Cap the logical stack UNDER the memory budget so a runaway search throws a
    // recoverable resource_error(stack) — mapped by the Prolog classifier to a
    // {type:"resource_exhausted"} envelope — instead of growing the wasm heap
    // until the browser abort()s the tab (verified by wasm/test/error_probe.mjs).
    // CRUCIAL: the cap MUST be set INSIDE the forEach goal below, not on this
    // parent engine - a {engine:true} throwaway engine does NOT inherit the
    // parent's stack_limit; it defaults to 1GB (measured), above a mobile
    // browser's ~300MB ceiling, so the tab could abort before the limit fires.
    // The limit rides in the goal as a BOUND variable (Limit), NOT string-
    // concat'd, so a caller-supplied value can neither inject Prolog nor arrive
    // as the wrong type. Validate to a POSITIVE INTEGER: a float/string/0/NaN
    // would type-error set_prolog_flag and abort the whole request, so fall
    // back to the 256MB default. Caller-overridable via msg.stackLimit.
    const stackLimit = Number.isInteger(msg.stackLimit) && msg.stackLimit > 0
      ? msg.stackLimit : 256000000;

    // forEach runs the goal asynchronously (yield every `heartbeat` inferences)
    // and engine:true gives each request a throwaway engine so per-run state
    // doesn't accumulate on the reused instance. (browser_dispatch/3 ALSO
    // resets the three instance globals at the top of every dispatch — the
    // throwaway engine does not clear module dynamics.) The heartbeat is not
    // load-bearing (gate #1): 50k is a mild default, caller-overridable.
    //
    // Verb + Payload ride as BOUND variables (never string-concatenated): the
    // JS->Prolog binding delivers the verb string as the atom dispatch/3
    // matches on, and the request JSON as one opaque payload atom that
    // browser_dispatch/3 json_read_dict's so every value lands with the right
    // Prolog type (JSON both ways — see solve_browser.pl).
    const heartbeat = msg.heartbeat || 50000;
    let json = null;
    await Prolog.forEach(
      "set_prolog_flag(stack_limit, Limit), browser_dispatch(Verb, Payload, Json)",
      { Verb: verb, Payload: JSON.stringify(req), Limit: stackLimit },
      (bindings) => { if (json === null) json = bindings.Json; },
      { engine: true, heartbeat }
    );
    if (json === null) {
      // browser_dispatch/3 is total (it backstops even a failing dispatch with
      // an internal-error envelope), so reaching this is an engine bug.
      fail("browser_dispatch/3 failed (engine bug: every dispatch path must tag an outcome or throw)");
      return;
    }
    self.postMessage({ type: "response", id, envelope: JSON.parse(json) });
  } catch (err) {
    fail(String((err && err.message) || err));
  }
};
