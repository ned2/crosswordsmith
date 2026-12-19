// crosswordsmith.mjs - the client-side SDK facade (wasm-sdk-strategy §5).
//
// createCrosswordsmith() bakes the whole Worker story in: it spawns the engine
// Worker (wasm/client/worker.js, generated from worker.src.js) plus — per the sparePolicy option: eager
// (default) | idle | lazy — a warmed spare, serializes requests through an
// id-correlated single-flight FIFO queue, and dresses cancellation as an
// AbortSignal over worker.terminate() with generation fencing. Consumers
// only ever see typed envelopes:
//
//   import { createCrosswordsmith, randomSeed } from ".../sdk/crosswordsmith.mjs";
//   const cw = await createCrosswordsmith();          // resolves engine-ready
//   const res = await cw.arrange({ clues, size: 15, seed: randomSeed() },
//                                { signal });
//   if (res.status === "success") render(res.result);
//
// Design decisions this file implements (see the plan for the rationale):
// - typed method-per-verb over ONE private RPC; no generic query(goal).
// - the reply is the engine's discriminated envelope (success | failure |
//   error) — all three RESOLVE the promise; rejection is reserved for
//   cancellation (CancelledError) and transport disasters.
// - cancellation = worker.terminate() + promote the warm spare. A yield-free
//   CPU-bound DFS cannot be interrupted cooperatively, and a terminated worker
//   posts nothing — so "cancelled" is a promise-rejection type only, never a
//   wire envelope. Single-flight means at most ONE request is ever posted to
//   the instance, so terminate kills exactly that request; still-queued
//   requests simply continue on the promoted spare. Late replies from a
//   terminated worker are dropped by generation fencing.
// - capabilities() is ENGINE-sourced (a round-trip), not a JS hardcode that
//   would lie after a qlf swap (OQ-4). createCrosswordsmith() performs one
//   capabilities round-trip at init, so it resolves only when the engine is
//   actually ready and cw.version can report engine provenance.

const SDK_VERSION = "0.2.0";

// Default engine-asset location: the in-repo layout, where sdk/ and client/
// are siblings. Routed through a const — NOT written literally inside
// new URL(...) — because bundlers (Vite, webpack 5) statically pattern-match
// `new URL("<literal>", import.meta.url)` and try to resolve the path at
// build time; wasm/client/ is copied out of band and is never in a consumer's
// module graph, so that analysis can only produce a build warning. The const
// keeps resolution a runtime concern, which is what it is.
// NB: if this file is BUNDLED, import.meta.url becomes the bundled chunk's
// URL and this default resolves relative to that — bundling consumers must
// pass assetBaseUrl explicitly.
const DEFAULT_ASSET_DIR = "../client/";

// Draw an app-side seed for "regenerate": an integer in [0, 1e9], matching the
// CLI's --shuffle draw (random_between(0, 1_000_000_000, N)). Keep seeds in
// this range: a float or a value above 2^53 fails the engine's integer guard
// (typed validation error) or risks JSON precision loss.
export function randomSeed() {
  return Math.floor(Math.random() * 1_000_000_001);
}

// The JS-side cancellation rejection. Deliberately NOT an envelope type.
export class CancelledError extends Error {
  constructor(message = "cancelled") {
    super(message);
    this.name = "CancelledError";
  }
}

export async function createCrosswordsmith(options = {}) {
  // Engine assets (worker.js + swipl-web.{js,wasm,data} + crosswordsmith.qlf)
  // live in one directory; default to the in-repo layout. Consumers hosting
  // the assets elsewhere (or bundling this file — see DEFAULT_ASSET_DIR) pass
  // assetBaseUrl.
  const base = options.assetBaseUrl ?? new URL(DEFAULT_ASSET_DIR, import.meta.url);
  const assetBaseUrl = new URL(String(base).endsWith("/") ? base : base + "/",
                               import.meta.url);
  // The worker script: worker.js by default (no-cache, revalidated at every
  // engine start), or the content-hashed worker.<sha12>.js a consumer reads
  // from build-manifest.json's "worker" record and serves immutable.
  const workerUrl = new URL(options.workerUrl ?? "worker.js", assetBaseUrl);
  const defaults = {};
  if (Number.isInteger(options.stackLimit) && options.stackLimit > 0) {
    defaults.stackLimit = options.stackLimit;
  }
  if (Number.isInteger(options.heartbeat) && options.heartbeat > 0) {
    defaults.heartbeat = options.heartbeat;
  }

  // Spare-worker policy (payload plan Phase 5). The spare exists for ONE
  // reason: cancellation is worker.terminate(), so recovery latency after a
  // cancel is "promote a warmed standby" (fast) or "cold-boot a worker"
  // (slow). Policies trade that recovery latency against idle workers:
  //   eager (default) - spawn the spare as soon as the active engine is warm
  //          (still within create(), but after the active worker's start-up
  //          rather than alongside it, so the two do not compete for CPU),
  //          and re-warm one whenever it is consumed (again once the new
  //          active is warm). Prompt recovery, 2 workers.
  //   idle  - create the spare after the first successful response, via
  //          requestIdleCallback (bounded-timeout fallback where the API is
  //          missing). One worker until the instance proves it's in use.
  //   lazy  - never pre-warm. A replacement is created only when work needs
  //          one (a queued/new request); a cancel with nothing queued leaves
  //          zero workers until the next request cold-boots one.
  const SPARE_POLICIES = ["eager", "idle", "lazy"];
  const sparePolicy = options.sparePolicy ?? "eager";
  if (!SPARE_POLICIES.includes(sparePolicy)) {
    throw new TypeError(
      "createCrosswordsmith: unknown sparePolicy \"" + sparePolicy +
      "\" (expected " + SPARE_POLICIES.join(" | ") + ")");
  }

  let seq = 0;          // request id counter (r-1, r-2, ...)
  const queue = [];     // jobs accepted but not yet posted (single-flight FIFO)
  let inflight = null;  // the ONE job currently posted to the active worker
  let active = null;    // { worker, dead } - the serving instance
  let spare = null;     // a warmed standby (already fetched wasm + loaded qlf)
  let disposed = false;
  let idleWarmArmed = false; // idle policy: at most one scheduled pre-warm

  // --- worker lifecycle ------------------------------------------------------

  function spawnWarm() {
    const record = { worker: new Worker(workerUrl), dead: false };
    record.worker.onmessage = (ev) => onWorkerMessage(record, ev.data || {});
    record.worker.onerror = (ev) => onWorkerError(record, ev);
    record.worker.postMessage({ type: "warm" });
    return record;
  }

  function ensureSpare() {
    if (!disposed && !spare) spare = spawnWarm();
  }

  // idle policy: pre-warm the spare off the critical path. requestIdleCallback
  // with a bounded timeout where available (so a busy main thread still warms
  // within 2s), a plain bounded timer elsewhere (Workers, Safari).
  function scheduleIdleWarm() {
    if (disposed || spare || idleWarmArmed) return;
    idleWarmArmed = true;
    const warm = () => { idleWarmArmed = false; ensureSpare(); };
    if (typeof requestIdleCallback === "function") {
      requestIdleCallback(warm, { timeout: 2000 });
    } else {
      setTimeout(warm, 250);
    }
  }

  // Policy hook: a spare was consumed (or found absent) — arrange for the
  // next one. eager re-warms as soon as the active engine is warm (now, if it
  // already is; otherwise its `warmed` message does it — see onWorkerMessage),
  // idle re-warms when the thread is idle, lazy never pre-warms.
  function replenishSpare() {
    if (sparePolicy === "eager") { if (active && active.warmed) ensureSpare(); }
    else if (sparePolicy === "idle") scheduleIdleWarm();
  }

  // Retire a worker for good: no message from it may ever settle anything
  // again (generation fence — a late "response" from a terminated instance
  // must not resolve a cancelled promise).
  function retire(record) {
    if (!record) return;
    record.dead = true;
    record.worker.terminate();
  }

  // Replace a retired active. `needNow` says work is waiting (a queued job, a
  // failing job's replacement): without it the lazy policy leaves active null
  // — dispatchNext cold-boots on the next request — which is also what makes
  // "cancel during dispose spawns nothing" hold by construction there. eager/
  // idle always keep a serving instance so a later request never pays a full
  // cold boot.
  function promoteSpare(needNow) {
    if (disposed) { spare = null; return; }
    if (sparePolicy === "lazy" && !spare && !needNow) {
      active = null;
      return;
    }
    active = spare || spawnWarm();
    spare = null;
    replenishSpare();
  }

  function onWorkerMessage(record, msg) {
    if (record.dead) return;                       // fenced: terminated instance
    if (msg.type === "warmed") {
      // eager policy's trigger: start the spare only once the active engine
      // is up. Spawning both at create() made two engines boot at once, and
      // the contention (two wasm compiles, two PL_initialise runs) delayed
      // the active one's readiness (~18 ms locally, more on low-core devices).
      record.warmed = true;
      if (record === active && sparePolicy === "eager") ensureSpare();
      return;
    }
    if (msg.type !== "response") return;           // pong: nothing to do
    if (record !== active) return;                 // stale instance
    if (!inflight || msg.id !== inflight.id) return; // stray/duplicate reply
    const job = inflight;
    inflight = null;
    settle(job, "resolve", msg.envelope);
    // idle policy's trigger: the engine has served a response (any envelope
    // status — the WORKER worked), so this instance is in real use; warm the
    // spare off the critical path. No-op for eager (spare already standing)
    // and lazy (never pre-warms).
    replenishSpare();
    dispatchNext();
  }

  // A script-level worker error (not a solver outcome — those arrive as error
  // envelopes): fail the posted job and swap in the spare so the SDK recovers.
  function onWorkerError(record, ev) {
    if (record.dead || record !== active) return;
    retire(active);
    promoteSpare(inflight !== null || queue.length > 0);
    if (inflight) {
      const job = inflight;
      inflight = null;
      settle(job, "reject",
             new Error("engine worker error: " + (ev && ev.message || "unknown")));
      dispatchNext();
    }
  }

  // --- the single-flight queue ----------------------------------------------

  function settle(job, how, value) {
    if (job.settled) return;
    job.settled = true;
    if (job.signal && job.onAbort) {
      job.signal.removeEventListener("abort", job.onAbort);
    }
    (how === "resolve" ? job.resolve : job.reject)(value);
  }

  function dispatchNext() {
    if (disposed || inflight) return;
    while (queue.length > 0 && queue[0].settled) queue.shift();
    if (queue.length === 0) return;
    if (!active) active = spawnWarm();  // lazy: cold-boot on demand
    inflight = queue.shift();
    active.worker.postMessage({
      type: "request",
      request: { v: 1, id: inflight.id, verb: inflight.verb, params: inflight.params },
      ...defaults,
    });
  }

  function cancelJob(job) {
    if (job.settled) return;
    if (job === inflight) {
      // The only request posted to the instance: hard-kill it and promote the
      // warmed spare. Queued jobs are untouched — they were never posted.
      // (Under lazy with an empty queue nothing replaces the killed worker —
      // including during dispose — until the next request cold-boots one.)
      inflight = null;
      retire(active);
      promoteSpare(queue.length > 0);
      settle(job, "reject", new CancelledError());
      dispatchNext();
    } else {
      const at = queue.indexOf(job);
      if (at >= 0) queue.splice(at, 1);
      settle(job, "reject", new CancelledError());
    }
  }

  function request(verb, params, { signal } = {}) {
    if (disposed) {
      return Promise.reject(new Error("createCrosswordsmith instance disposed"));
    }
    if (signal && signal.aborted) {
      return Promise.reject(new CancelledError());
    }
    return new Promise((resolve, reject) => {
      const job = {
        id: "r-" + (++seq), verb, params,
        resolve, reject, signal, onAbort: null, settled: false,
      };
      if (signal) {
        job.onAbort = () => cancelJob(job);
        signal.addEventListener("abort", job.onAbort, { once: true });
      }
      queue.push(job);
      dispatchNext();
    });
  }

  // Unwrap a success envelope or throw (for SDK-internal round-trips).
  async function requireSuccess(verb, params) {
    const env = await request(verb, params);
    if (env.status !== "success") {
      const why = env.status === "error"
        ? env.error.type + ": " + env.error.message
        : "failure";
      throw new Error("crosswordsmith " + verb + " failed (" + why + ")");
    }
    return env.result;
  }

  // --- boot: active (+ spare per policy), then one engine round-trip ---------

  active = spawnWarm();
  // eager warms its spare once the active engine reports `warmed`, which is
  // before the capabilities round-trip below completes (so create() still
  // resolves with two workers); idle warms its spare after the first
  // response — which that round-trip is; lazy never pre-warms.
  const initCaps = await requireSuccess("capabilities", {});

  return {
    // The typed verb surface. The reply is the engine's envelope: check
    // res.status ("success" | "failure" | "error") — a legitimate "no layout"
    // is a failure, not a rejection. { signal } cancels: queued requests are
    // dequeued, an in-flight one hard-kills its worker (terminate + warm-spare
    // promote); either way the promise rejects with CancelledError.
    arrange(input, opts = {}) {
      return request("arrange", input, opts);
    },

    // Validate a layout (an arrange result) against a house-style profile.
    // Always a success envelope when the input is well-formed: a FAIL verdict
    // lives INSIDE the report — it is an answer, not an error.
    lint(input, opts = {}) {
      return request("lint", input, opts);
    },

    // Transform a layout to ipuz (result = the ipuz JSON document) or Exolve
    // (result = {format:"text", body}).
    export(input, opts = {}) {
      return request("export", input, opts);
    },

    // Fill an in-memory stock-grid mask from UTF-8 dictionary text. Optional
    // seeds use the same canonical/thin fragment shapes as the CLI.
    fill(input, opts = {}) {
      return request("fill", input, opts);
    },

    // Engine-sourced, fresh each call (OQ-4): the verb list the loaded qlf
    // actually answers for, plus engine provenance.
    capabilities() {
      return requireSuccess("capabilities", {});
    },

    // sdk = this facade; engine = what the init capabilities round-trip
    // reported (the qlf's own answer, not a JS constant).
    version: Object.freeze({
      sdk: SDK_VERSION,
      engine: initCaps.engine,
    }),

    // Terminate both workers and reject anything pending. The instance is
    // dead afterwards; create a new one to continue.
    dispose() {
      if (disposed) return;
      disposed = true;
      const pending = inflight ? [inflight, ...queue] : [...queue];
      inflight = null;
      queue.length = 0;
      for (const job of pending) {
        settle(job, "reject", new CancelledError("disposed"));
      }
      retire(active);
      retire(spare);
      active = spare = null;
    },
  };
}
