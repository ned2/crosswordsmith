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
//        app now (the ~2MB wasm fetch + instantiate + state load) so a later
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
// swipl-web.data (built with `ninja swipl-web`), swipl-web.deferred.wasm (the
// part of the engine start-up does not need: "The deferred file" below; a
// build whose .wasm is not split has none) and crosswordsmith.prc (the
// app's saved state: SWI's boot code + library(wasm) + the app and its
// libraries, made by wasm/build/make-state.sh) — under the content-hashed names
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
// a new js with a long-cached stale wasm/data/state. They are stamped in rather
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
// no-op catch only marks the early promise as handled (as for the state below).
// Issued FIRST and at high priority: on a bandwidth-bound link the .wasm and
// swipl-web.js are the critical path. The state (below) is needed a little
// later, once the .wasm is instantiated (PL_initialise boots from it), so it
// keeps the default priority. Priority hints are ignored where unsupported.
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

// Start the download of the app's saved state now too, before importScripts,
// so it overlaps the engine's start-up. The engine boots FROM these bytes: they
// hold SWI's boot code, library(wasm), the app and its libraries as one
// runtime-class state (wasm/build/make-state.sh), so they replace boot.prc +
// use_module(library(wasm)) + consulting the app .qlf and its 21 library .qlf
// files one by one. The .data then carries only ABI and the autoload INDEX.pl
// files. preRun (below) holds Emscripten's run until the bytes are here, and
// they are handed to the engine IN MEMORY just before PL_initialise. The URL
// is resolved ABSOLUTE against this worker (no `window` here to derive a base
// from), through the stamped hashed name (ASSET_NAMES). A failure (network
// error, or a non-2xx status) rejects init() through wasmFailed, like a failed
// .wasm; the no-op catch below only marks the promise as handled, so an early
// failure can never fire unhandledrejection before init() gets to it.
performance.mark("xws:state-request");
const STATE_BYTES = fetch(
  new URL("./" + assetName("crosswordsmith.prc"), self.location.href).href
).then(async (resp) => {
  if (!resp.ok)
    throw new Error("crosswordsmith.prc fetch failed: HTTP " + resp.status);
  return new Uint8Array(await resp.arrayBuffer());
});
STATE_BYTES.catch(() => {});

// Emscripten MODULARIZE output defines the global SWIPL after importScripts.
importScripts("./" + assetName("swipl-web.js"));
performance.mark("xws:engine-js");

// --- The deferred file -------------------------------------------------------
// wasm/build/split-wasm.py moved the C functions that start-up and ordinary
// requests do not run into swipl-web.deferred.wasm. In swipl-web.wasm each of
// them is a placeholder import, named by its slot in the shared function table;
// instantiating the deferred file writes the real functions into those slots.
// It is loaded
//  - in the background, once the engine has been idle for DEFERRED_IDLE_MS
//    after a reply. Any request resets the wait: the download and compilation
//    would compete with it. A spare engine is only warmed, gets no request and
//    so never loads the file.
//  - or by the first placeholder called before that (callDeferred). C code is
//    waiting for that call's result, so this load is synchronous.
// Same directory, credentials and CSP needs as swipl-web.wasm.
const DEFERRED_URL = new URL("./" + assetName("swipl-web.deferred.wasm"), self.location.href).href;
const DEFERRED_IDLE_MS = 3000;
// The background download is given up after this long without a byte.
const DEFERRED_STALL_MS = 10000;
// A synchronous request blocks this thread, so nothing can watch its progress:
// this limits the WHOLE download. A minute lets about 50 kbit/s through (with
// the file compressed), and the request can still be cancelled meanwhile.
const DEFERRED_SYNC_MS = 60000;
// Background attempts per engine; a needed file is still loaded on demand.
const DEFERRED_TRIES = 3;
const deferred = {
  exports: null,     // swipl-web.wasm's exports, which the deferred file imports
  table: null,       // the shared function table
  needed: false,     // swipl-web.wasm has placeholders (it is a split build)
  loaded: false,
  loading: null,     // the background load's AbortController
  tries: 0,
  idleTimer: null,
  requests: 0,       // requests not yet answered
  fatal: null,       // the error that ended this engine (see deferredFatal)
};

function linkDeferred(mod) {
  if (deferred.loaded) return;
  new WebAssembly.Instance(mod, { primary: deferred.exports });
  deferred.loaded = true;
}

function loadDeferredNow() {
  const xhr = new XMLHttpRequest();
  xhr.open("GET", DEFERRED_URL, false);
  xhr.responseType = "arraybuffer";
  xhr.timeout = DEFERRED_SYNC_MS;
  xhr.send();
  if (xhr.status !== 200) throw new Error("HTTP " + xhr.status);
  linkDeferred(new WebAssembly.Module(xhr.response));
  if (deferred.loading) deferred.loading.abort();
}

// A placeholder that cannot be served leaves C code abandoned mid-call, so this
// engine must not answer anything again: a wrong answer could follow. No reply
// is posted (see onmessage). The uncaught error reaches worker.onerror instead,
// on which the SDK rejects the request ("engine worker error: ...") and
// replaces the worker, so a later request tries the file again. During start-up
// it fails init() like any other missing file.
function deferredFatal(err) {
  if (!deferred.fatal) {
    const fatal = new Error("swipl-web.deferred.wasm could not be loaded: " + ((err && err.message) || err));
    deferred.fatal = fatal;
    if (Prolog) setTimeout(() => { throw fatal; });
  }
  return deferred.fatal;
}

function callDeferred(slot, args) {
  if (deferred.fatal) throw deferred.fatal;
  const placeholder = deferred.table.get(slot);
  if (!deferred.loaded) {
    performance.mark("xws:deferred-on-demand", { detail: slot });
    try { loadDeferredNow(); } catch (err) { throw deferredFatal(err); }
  }
  const real = deferred.table.get(slot);
  if (real === placeholder) throw deferredFatal(new Error("it does not match swipl-web.wasm (table slot " + slot + ")"));
  return real(...args);
}

// Emscripten's imports plus the placeholders, whose module wasm-split names
// "placeholder.deferred".
function withPlaceholders(imports) {
  const placeholders = new Proxy({}, {
    get: (_, slot) => (...args) => callDeferred(Number(slot), args),
  });
  return new Proxy(imports, {
    get: (target, name) => {
      if (name !== "placeholder.deferred") return target[name];
      deferred.needed = true;
      return placeholders;
    },
  });
}

// A failure here breaks nothing: the engine runs without the file. Warn, and
// try again after a later reply.
async function loadDeferredInBackground() {
  const controller = new AbortController();
  deferred.loading = controller;
  deferred.tries++;
  let timer = null;
  const progress = () => {
    clearTimeout(timer);
    timer = setTimeout(() => controller.abort(new Error("no data for " + DEFERRED_STALL_MS / 1000 + " s")), DEFERRED_STALL_MS);
  };
  try {
    progress();
    const resp = await fetch(DEFERRED_URL, { credentials: "same-origin", priority: "low", signal: controller.signal });
    if (!resp.ok) throw new Error("HTTP " + resp.status);
    const reader = resp.body.getReader();
    const chunks = [];
    for (;;) {
      progress();
      const { done, value } = await reader.read();
      if (done) break;
      chunks.push(value);
    }
    clearTimeout(timer);
    const mod = await WebAssembly.compile(await new Blob(chunks).arrayBuffer());
    linkDeferred(mod);
    performance.mark("xws:deferred-loaded");
  } catch (err) {
    if (!deferred.loaded)
      console.warn("swipl-web.deferred.wasm: background load failed (" + ((err && err.message) || err) + ")");
  }
  clearTimeout(timer);
  deferred.loading = null;
}

function requestStarted() {
  deferred.requests++;
  clearTimeout(deferred.idleTimer);
}
function requestAnswered() {
  if (--deferred.requests || !Prolog || !deferred.needed || deferred.loaded ||
      deferred.loading || deferred.fatal || deferred.tries >= DEFERRED_TRIES) return;
  deferred.idleTimer = setTimeout(loadDeferredInBackground, DEFERRED_IDLE_MS);
}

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
  // The instance's linear memory (captured in instantiateWasm: HEAPU8 is not
  // exported) and the state's bytes once downloaded (set in preRun).
  let wasmMemory = null;
  let stateBytes = null;
  // Copy the state into the heap and preset it as the resource database. A
  // failure throws, which stops PL_initialise from booting the image's
  // default (absent) boot file: the throw propagates out of SWI's
  // onRuntimeInitialized into Emscripten's async run(), which SWIPL()'s
  // promise awaits, so it rejects init() (no unhandled rejection).
  function presetState(M) {
    let err = null;
    if (!stateBytes || !wasmMemory)
      err = new Error("crosswordsmith.prc: no state bytes or wasm memory at PL_initialise");
    else {
      const n = stateBytes.length;
      const ptr = M._malloc(n);
      if (!ptr) err = new Error("crosswordsmith.prc: out of memory copying the state");
      else {
        // view taken after malloc: a heap growth replaces memory.buffer
        new Uint8Array(wasmMemory.buffer, ptr, n).set(stateBytes);
        stateBytes = null;
        if (!M._PL_set_resource_db_mem(ptr, n))
          err = new Error("crosswordsmith.prc is not a valid saved state");
      }
    }
    if (err) throw err;
  }
  ready = Promise.race([SWIPL({
    // No -x: the state is preset as the resource database (see the
    // _PL_initialise wrapper below). With a runtime-class state preset,
    // PL_initialise does not parse the command line at all; the state's own
    // options (saved with it) apply, so the engine is quiet without -q.
    arguments: [],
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
        .then(async (mod) => {
          const instance = await WebAssembly.instantiate(mod, withPlaceholders(imports));
          const all = Object.values(instance.exports);
          wasmMemory = all.find((x) => x instanceof WebAssembly.Memory) || null;
          deferred.table = all.find((x) => x instanceof WebAssembly.Table) || null;
          deferred.exports = instance.exports;
          receiveInstance(instance, mod);
        })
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
      // PL_initialise needs the state: hold Emscripten's run with a run
      // dependency until its bytes are here (state-fetched = that moment). A
      // failed download rejects init() through wasmFailed instead of leaving
      // the run held forever.
      M.addRunDependency("crosswordsmith.prc");
      STATE_BYTES.then((bytes) => {
        stateBytes = bytes;
        performance.mark("xws:state-fetched");
        M.removeRunDependency("crosswordsmith.prc");
      }, wasmFailed);
      // SWI's pre-js sets onRuntimeInitialized (it creates the Prolog
      // instance: PL_initialise); a caller-supplied one would be overwritten,
      // so wrap it here, after it is set and before run() calls it.
      const prologInit = M.onRuntimeInitialized;
      M.onRuntimeInitialized = function (...args) {
        performance.mark("xws:prolog-init");
        return prologInit.apply(this, args);
      };
      // That constructor runs PL_initialise (loads the state: boot code, the
      // app and its libraries) and THEN use_module(library(wasm)) (already in
      // the state, so close to a no-op): split the two. Its
      // cwrap looks up Module._PL_initialise when `new Prolog` runs, after
      // preRun, so it calls this wrapper. Were that lookup ever earlier,
      // the mark would be absent and the state never preset (the headless
      // start-up check and every request would fail).
      //
      // The wrapper first presets the state as SWI's resource database, from
      // a copy in the wasm heap (PL_set_resource_db_mem). Booting it with -x
      // from a MEMFS file instead reads every byte through SWI's stream layer
      // (position-tracked, byte by byte); from memory, zip reads are memcpy.
      // The runtime is initialised here (malloc is safe; in preRun it is
      // not yet). The buffer is never freed: the archive stays open on it.
      const plInitialise = M._PL_initialise;
      M._PL_initialise = function (...args) {
        presetState(M);
        const rc = plInitialise.apply(this, args);
        performance.mark("xws:pl-initialised");
        return rc;
      };
    }],
    // Two run dependencies: the .data package (added when SWIPL() starts,
    // removed once runWithFS has unpacked it into the FS) and the state (held
    // in preRun until its bytes are here). 0 = both are in (startupTiming
    // keeps the first 0 if there were ever more).
    monitorRunDependencies: (n) => { if (n === 0) performance.mark("xws:data"); },
  }), wasmFailure]).then(async (module) => {
    performance.mark("xws:runtime");
    if (deferred.fatal) throw deferred.fatal;
    Prolog = module.prolog;
    // NB: the search's stack cap is NOT set here. Prolog stacks are heap-backed and
    // grow with the wasm heap (ALLOW_MEMORY_GROWTH), so an over-large limit lets a
    // runaway grow the heap until the browser abort()s the tab uncatchably - we want
    // a recoverable resource_error(stack) first. But the search runs in a per-request
    // {engine:true} engine that does NOT inherit this parent engine's stack_limit
    // (it defaults to 1GB - measured), so capping it here would be a no-op for the
    // search. The cap is applied INSIDE the forEach goal instead (see onmessage).
    // The app is already loaded: it is part of the state PL_initialise booted
    // from (made by the wasm swipl under node - word-size specific, like any
    // qlf; see wasm/build/make-state.sh).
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
  // (Not after deferredFatal: that ends the engine, and worker.onerror reports it.)
  const fail = (message) => self.postMessage({
    type: "response", id,
    envelope: { v: 1, id, verb, status: "error",
                error: { type: "internal", message } },
  });

  requestStarted();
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
    // SWI's JS bridge may have caught the error and carried on: never trust a
    // result computed after a placeholder failed.
    if (deferred.fatal) return;
    if (json === null) {
      // browser_dispatch/3 is total (it backstops even a failing dispatch with
      // an internal-error envelope), so reaching this is an engine bug.
      fail("browser_dispatch/3 failed (engine bug: every dispatch path must tag an outcome or throw)");
      return;
    }
    self.postMessage({ type: "response", id, envelope: JSON.parse(json) });
  } catch (err) {
    if (deferred.fatal && Prolog) return;
    fail(String((err && err.message) || err));
  } finally {
    requestAnswered();
  }
};
