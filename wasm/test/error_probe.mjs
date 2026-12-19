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
//   heavy-default          the ~38M search under the normal 256MB cap
//                          COMPLETES (36 words) - the cap doesn't harm real work
//   heavy-capped           the same search under a tiny stack cap (see
//                          HEAVY_STACK_CAP - sized off the measured peak) ->
//                          {error.type:"resource_exhausted"} (the classifier's
//                          resource_error(stack) mapping), NOT a wasm-heap-
//                          growth tab abort. Only holds because the cap is
//                          applied INSIDE the forEach engine; a parent-set
//                          limit is ignored by the {engine:true} search.
//   missing-asset:*        a worker whose stamped asset name points at a
//                          missing file -> a prompt internal-error envelope
//                          naming the asset, and no unhandled rejection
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
//   - the HEAVY search completes at L=750000 and throws resource_error(stack)
//     at L=720000 -> its true peak is ~730-750KB;
//   - the dispatch machinery end-to-end (JSON parse -> resolvers -> a toy
//     solve -> envelope emit) fits under L=180000.
// 300000 sits ~1.7x ABOVE that machinery floor (so the error cannot fire
// before the search proper - the failure would be a pass for the wrong
// reason) and ~2.4x BELOW the measured peak (so the search reliably trips it,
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

  { name: 'heavy-capped-recoverable',   // cap « the measured ~750KB peak (see HEAVY_STACK_CAP)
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
const missingAssetCases = [
  { name: 'missing-asset:qlf', asset: 'crosswordsmith.qlf',
    want: /crosswordsmith\.qlf fetch failed: HTTP 404/ },
];
for (const c of missingAssetCases) {
  const hashed = JSON.parse(workerSrc.match(/^const ASSET_NAMES = (.*);$/m)[1])[c.asset];
  const broken = 'self.addEventListener("unhandledrejection", (e) => postMessage({ type: "unhandled", reason: String(e.reason) }));\n'
    + workerSrc.replace(`"${hashed}"`, `"missing.${hashed}"`);
  const route = `**/client/worker-missing-${c.asset}.js`;
  await page.route(route, (r) => r.fulfill({ contentType: 'text/javascript', body: broken }));
  const r = await page.evaluate(async (url) => {
    const w = new Worker(url);
    const unhandled = [];
    const reply = await new Promise((resolve) => {
      w.onmessage = (ev) => {
        if (ev.data.type === 'unhandled') unhandled.push(ev.data.reason);
        if (ev.data.type === 'response') resolve(ev.data.envelope);
      };
      setTimeout(() => resolve({ status: 'timeout' }), 30000);
      w.postMessage({ type: 'request', request: { v: 1, id: 'm', verb: 'capabilities', params: {} } });
    });
    await new Promise((res) => setTimeout(res, 200));   // let any late rejection report
    w.terminate();
    return { reply, unhandled };
  }, `./worker-missing-${c.asset}.js`);
  await page.unroute(route);
  const pass = r.reply.status === 'error' && r.reply.error?.type === 'internal'
    && c.want.test(r.reply.error.message) && r.unhandled.length === 0;
  if (!pass) fail++;
  console.log(`  ${pass ? 'PASS' : 'FAIL'}  ${c.name}`);
  console.log(`         reply=${r.reply.status === 'error' ? `error(${r.reply.error.type}: "${String(r.reply.error.message).slice(0, 100)}")` : r.reply.status}`
    + `  unhandled=${JSON.stringify(r.unhandled)}`);
}

console.log(`\n${fail === 0 ? 'error-paths OK' : `error-paths FAILED (${fail})`}`);
await browser.close();
process.exit(fail === 0 ? 0 : 1);
