// error_probe.mjs - gate the browser build's UNHAPPY paths at the WORKER level
// (the happy path + facade behaviour is headless.mjs). Each case runs in a
// fresh worker, then re-runs a KNOWN-GOOD request on the SAME worker
// (liveness) - proving the failure was recoverable, not a dead tab / wedged
// instance. Asserts the v1 envelope taxonomy end-to-end under the real wasm
// build:
//
//   validation:bad-seed    seed:-1 -> {status:"error", error.type:"validation"}
//                          (a failing resolver must THROW-and-map, never the
//                          old bare-fail "no layout" masquerade)
//   failure:infeasible     strict no-crossing input -> {status:"failure",
//                          detail.reason:"unplaceable_words"} - a legitimate
//                          answer, not an error
//   heavy-default          the 36-word search under the normal 256MB cap
//                          COMPLETES (36 words) - the cap doesn't harm real work
//   heavy-capped           the same search under a tiny stack cap (see
//                          HEAVY_STACK_CAP - sized off the measured peak) ->
//                          {error.type:"resource_exhausted"} (the classifier's
//                          resource_error(stack) mapping), NOT a wasm-heap-
//                          growth tab abort. Only holds because the cap is
//                          applied INSIDE the forEach engine; a parent-set
//                          limit is ignored by the {engine:true} search.
//   missing-asset:*        a worker whose stamped asset name (.prc, .wasm)
//                          points at a missing file -> a prompt internal-
//                          error envelope naming the asset (never a hang),
//                          and no unhandled rejection
//   corrupt-asset:state    the state served 200 but not a zip -> a prompt
//                          internal-error envelope (the in-memory preset
//                          rejects it before PL_initialise), no hang and no
//                          unhandled rejection
//   wrong-mime:wasm-*      the wasm served without application/wasm -> the
//                          worker warns, falls back to ArrayBuffer
//                          compilation, and still serves
//
// Prereq: server for the wasm/ tree on $URL's origin + Playwright in
// wasm/test. Run: node wasm/test/error_probe.mjs (exit 0 = all pass).

import { chromium } from 'playwright';
import { HEAVY } from './heavy_words.mjs';

const URL = process.env.URL || 'http://127.0.0.1:8080/client/harness.html?noauto=1';
const TOY = ['CAT', 'CAR', 'ARC', 'RAT', 'TAR'];
const clues = (ws) => ws.map(a => ({ answer: a }));

const browser = await chromium.launch({ channel: 'chrome', headless: true, args: ['--no-sandbox'] });
const page = await browser.newPage();
page.on('pageerror', e => console.log(`[pageerror] ${e.message}`));
await page.goto(URL, { waitUntil: 'load' });

// Send one request message, capture its envelope, then send a KNOWN-GOOD
// request on the SAME worker and report whether it still succeeds (liveness).
async function run(msg) {
  return await page.evaluate(async ({ msg, TOY }) => {
    const good = {
      type: 'request',
      request: { v: 1, id: 'good', verb: 'arrange',
                 params: { clues: TOY.map(a => ({ answer: a })), size: 5, bestEffort: true } },
    };
    const w = new Worker('./worker.js');
    const once = (send) => new Promise((resolve) => {
      w.onmessage = (ev) => {
        const m = ev.data;
        if (m.type === 'response') resolve(m.envelope);
      };
      setTimeout(() => resolve({ status: 'timeout' }), 60000);
      w.postMessage(send);
    });
    const reply = await once(msg);
    const alive = await once(good);
    w.terminate();
    return { reply, alive };
  }, { msg, TOY });
}

const recoverable = (a) => a.status === 'success' && a.result.words.length === 5;
const req = (params, extra = {}) =>
  ({ type: 'request', request: { v: 1, id: 'probe', verb: 'arrange', params }, ...extra });

// heavy-capped's stack cap, sized from measurement (2026-07-06, stack_limit
// threshold probe: set_prolog_flag(stack_limit, L) then browser_dispatch of
// the HEAVY request under `node build.wasm/src/swipl.js`, bisecting L):
//   - the HEAVY search completes at L=1000000 and throws resource_error(stack)
//     at L=950000 (measured again on 2026-12-28, without the dispatch);
//   - the dispatch machinery end-to-end (JSON parse -> resolvers -> a toy
//     solve -> envelope emit) fits under L=180000.
// 300000 sits ~1.7x ABOVE that machinery floor (so the error cannot fire
// before the search proper - the failure would be a pass for the wrong
// reason) and ~3x BELOW the measured peak (so the search reliably trips it,
// with headroom for ratchet-driven peak drops). If heavy-capped starts
// failing after an arrange perf win, re-run the bisection and re-derive.
const HEAVY_STACK_CAP = 300000;

const cases = [
  { name: 'validation:bad-seed',
    msg: req({ clues: clues(TOY), size: 5, seed: -1 }),
    ok: ({ reply, alive }) => reply.status === 'error'
      && reply.error.type === 'validation'
      && !/no layout/i.test(reply.error.message)
      && recoverable(alive) },

  { name: 'failure:infeasible-strict',
    msg: req({ clues: clues(['AAAA', 'BBBB', 'CCCC']), size: 4 }),
    ok: ({ reply, alive }) => reply.status === 'failure'
      && reply.detail.reason === 'unplaceable_words'
      && recoverable(alive) },

  { name: 'heavy-default-completes',
    msg: req({ clues: clues(HEAVY), size: 15 }),
    ok: ({ reply, alive }) => reply.status === 'success'
      && reply.result.words.length === 36 && recoverable(alive) },

  { name: 'heavy-capped-recoverable',   // cap « the measured ~1MB peak (see HEAVY_STACK_CAP)
    msg: req({ clues: clues(HEAVY), size: 15 }, { stackLimit: HEAVY_STACK_CAP }),
    ok: ({ reply, alive }) => reply.status === 'error'
      && reply.error.type === 'resource_exhausted' && recoverable(alive) },
];

let fail = 0;
console.log(`error paths (fresh worker each; liveness = same worker serves a good request after):\n`);
for (const c of cases) {
  const r = await run(c.msg);
  const pass = c.ok(r);
  if (!pass) fail++;
  const e = r.reply;
  const replyStr = e.status === 'error' ? `error(${e.error.type}: "${String(e.error.message).slice(0, 80)}")`
    : e.status === 'failure' ? `failure(${e.detail.reason})`
    : e.status === 'success' ? `success(${e.result.words.length})`
    : e.status;
  const aliveStr = r.alive.status === 'success' ? `alive(${r.alive.result.words.length})` : `NOT-ALIVE(${r.alive.status})`;
  console.log(`  ${pass ? 'PASS' : 'FAIL'}  ${c.name}`);
  console.log(`         reply=${replyStr}  after=${aliveStr}`);
}
// --- missing assets: a deploy that lost a hashed file -------------------------
// Each case serves a copy of the real worker.js (routed at its own URL, so its
// relative asset URLs still resolve under /client/) with ONE stamped asset name
// pointed at a file that does not exist, then sends a request. The worker must
// answer with an internal-error envelope naming the asset, promptly (a hang is
// a failure), and must raise NO unhandled rejection: the copy reports any from
// inside the worker. Only a request is sent, never `warm` (the warm handler's
// own await is outside this contract).
const workerSrc = await page.evaluate(() => fetch('./worker.js', { cache: 'no-store' }).then((r) => r.text()));
const internalError = (re) => ({ reply, unhandled }) => reply.status === 'error'
  && reply.error?.type === 'internal' && re.test(reply.error.message) && unhandled.length === 0;
const missingAssetCases = [
  { name: 'missing-asset:state', asset: 'crosswordsmith.prc',
    ok: internalError(/crosswordsmith\.prc fetch failed: HTTP 404/) },
  { name: 'missing-asset:wasm', asset: 'swipl-web.wasm',   // the early compile: must reject, not hang
    ok: internalError(/swipl-web\.wasm fetch failed: HTTP 404/) },
  // The state downloads fine but is not a saved state (a truncated or
  // mis-served file): presetting it must fail init() with a clear message,
  // as a prompt internal error with no unhandled rejection.
  { name: 'corrupt-asset:state', asset: null,
    serve: { asset: 'crosswordsmith.prc', body: 'this is not a zip archive\n' },
    ok: internalError(/crosswordsmith\.prc is not a valid saved state/) },
  // The real wasm served as application/octet-stream: streaming compile must
  // refuse it and the worker must fall back (fetch again + ArrayBuffer
  // compile), warn, and still serve. Needs the page route to reach the
  // worker's own fetches - if it does not, no warning arrives and this fails.
  { name: 'wrong-mime:wasm-falls-back', asset: null,
    wasmContentType: 'application/octet-stream',
    ok: ({ reply, unhandled, warnings }) => reply.status === 'success' && unhandled.length === 0
      && warnings.some((w) => /streaming compile failed.*falling back/.test(w)) },
];
const assetNames = JSON.parse(workerSrc.match(/^const ASSET_NAMES = (.*);$/m)[1]);
for (const c of missingAssetCases) {
  const prelude =
    'self.addEventListener("unhandledrejection", (e) => postMessage({ type: "unhandled", reason: String(e.reason) }));\n'
    + 'const xwsWarn = console.warn; console.warn = (...a) => { postMessage({ type: "warn", text: a.join(" ") }); xwsWarn(...a); };\n';
  const body = prelude + (c.asset
    ? workerSrc.replace(`"${assetNames[c.asset]}"`, `"missing.${assetNames[c.asset]}"`)
    : workerSrc);
  const tag = c.name.replace(/[^a-z0-9]+/gi, '-');
  const routes = [[`**/client/worker-${tag}.js`, (r) => r.fulfill({ contentType: 'text/javascript', body })]];
  if (c.serve) {
    routes.push([`**/client/${assetNames[c.serve.asset]}`, (r) =>
      r.fulfill({ status: 200, contentType: 'application/octet-stream', body: c.serve.body })]);
  }
  if (c.wasmContentType) {
    routes.push([`**/client/${assetNames['swipl-web.wasm']}`, async (r) => {
      const real = await r.fetch();
      await r.fulfill({ response: real, headers: { ...real.headers(), 'content-type': c.wasmContentType } });
    }]);
  }
  for (const [url, handler] of routes) await page.route(url, handler);
  const r = await page.evaluate(async (url) => {
    const w = new Worker(url);
    const unhandled = [], warnings = [];
    const reply = await new Promise((resolve) => {
      w.onmessage = (ev) => {
        if (ev.data.type === 'unhandled') unhandled.push(ev.data.reason);
        if (ev.data.type === 'warn') warnings.push(ev.data.text);
        if (ev.data.type === 'response') resolve(ev.data.envelope);
      };
      setTimeout(() => resolve({ status: 'timeout' }), 30000);
      w.postMessage({ type: 'request', request: { v: 1, id: 'm', verb: 'capabilities', params: {} } });
    });
    await new Promise((res) => setTimeout(res, 200));   // let any late rejection report
    w.terminate();
    return { reply, unhandled, warnings };
  }, `./worker-${tag}.js`);
  for (const [url] of routes) await page.unroute(url);
  const pass = c.ok(r);
  if (!pass) fail++;
  console.log(`  ${pass ? 'PASS' : 'FAIL'}  ${c.name}`);
  console.log(`         reply=${r.reply.status === 'error' ? `error(${r.reply.error.type}: "${String(r.reply.error.message).slice(0, 100)}")` : r.reply.status}`
    + `  unhandled=${JSON.stringify(r.unhandled)}  warnings=${JSON.stringify(r.warnings).slice(0, 160)}`);
}

console.log(`\n${fail === 0 ? 'error-paths OK' : `error-paths FAILED (${fail})`}`);
await browser.close();
process.exit(fail === 0 ? 0 : 1);
