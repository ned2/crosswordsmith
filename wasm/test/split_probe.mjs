// split_probe.mjs - gate the split engine .wasm (wasm/build/split-wasm.py) and
// the worker's loading of its second file, swipl-web.deferred.wasm.
//
//   node, on the staged files: inputs the profile never saw are answered like
//   the whole engine answers them, and some of them do need the deferred file.
//   headless Chrome, through a server that can break the file: an early request
//   that needs it; the idle delay; a file that is missing, corrupt or stalled;
//   recovery through the SDK; cancelling; the spare engine; duplicate
//   downloads; a strict CSP under a sub-path.
//
// The stalled cases shorten the worker's two time limits (LIMITS below).
// Prereq: staged + stamped wasm/client/, Playwright in wasm/test.
// Run: ENGINE_SRC=<dir of the linked swipl-web.*> node wasm/test/split_probe.mjs

import { existsSync, readFileSync } from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { chromium } from 'playwright';
import { PROFILE } from '../build/engine-requests.mjs';
import { bootEngine, loadModule } from '../build/node-engine.mjs';

const WASM_ROOT = path.resolve(import.meta.dirname, '..');
const CLIENT = path.join(WASM_ROOT, 'client');
const ENGINE = process.env.ENGINE_SRC;
if (!ENGINE) { console.error('split_probe: set ENGINE_SRC'); process.exit(2); }
const say = console.log;
let failed = 0;
const check = (ok, name, detail = '') => {
  if (!ok) failed++;
  say(`  ${ok ? 'PASS' : 'FAIL'}  ${name}${detail ? `  ${detail}` : ''}`);
};
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// --- inputs the profile does not have -----------------------------------------
const clues = (words) => words.map((answer) => ({ answer }));
const { grid } = PROFILE.find((r) => r.name === 'fill').params;
const TOY = { verb: 'arrange', params: { clues: clues(['CAT', 'CAR', 'ARC', 'RAT', 'TAR']), size: 5 } };
const HELD_OUT = {
  'non-ASCII verb': { verb: 'é漢', params: {} },
  '4000-digit number': { verb: 'arrange', raw: `{"v":1,"id":"x","params":{"size":7,"clues":[{"answer":"CAT","meta":{"a":${'9'.repeat(4000)}}},{"answer":"TOE"}]}}` },
  'NUL in verb': { verb: 'ar\u0000range', params: {} },
  'version 1.0': { verb: 'arrange', raw: '{"v":1.0,"id":"x"}' },
  'deeply nested': { verb: 'arrange', raw: '['.repeat(100000) },
  'large id': { verb: 'capabilities', raw: JSON.stringify({ v: 1, id: Array.from({ length: 300 }, (_, i) => ({ [`k${i}`]: [i, -i, i / 7, 2 ** i] })) }) },
  Georgian: { verb: 'arrange', params: { clues: clues(['ქართული', 'ლი']), size: 12, bestEffort: true } },
  Thai: { verb: 'arrange', params: { clues: clues(['สวัสดี', 'ดี']), size: 12, bestEffort: true } },
  ligatures: { verb: 'arrange', params: { clues: clues(['ﬁX', 'ǆ', 'ŉ', 'ſ']), size: 12, bestEffort: true } },
  'size 100': { verb: 'arrange', params: { ...TOY.params, size: 100 } },
  'Greek dictionary': { verb: 'fill', params: { grid, dictionary: 'ΑΒΓ\nαβγ\nΣΑΣ\n'.repeat(200) } },
  'odd scores': { verb: 'fill', params: { grid, dictionary: 'CAT;5\nABC;7e3\nABD;1r3\nABE;0x1F\nABF;1.0Inf\nABG;1_000\n', minScore: 3 } },
};
// The one the browser cases use: quick, and it must need the deferred file.
const NEEDS = HELD_OUT['non-ASCII verb'];

say('held-out inputs (node): split engine vs whole engine');
const state = readFileSync(path.join(CLIENT, 'crosswordsmith.prc'));
const boot = (wasm, deferred) => bootEngine({ js: path.join(ENGINE, 'swipl-web.js'), home: ENGINE, state, wasm, deferred });
const whole = loadModule(path.join(ENGINE, 'swipl-web.wasm'));
const [first, second] = ['swipl-web.wasm', 'swipl-web.deferred.wasm'].map((f) => loadModule(path.join(CLIENT, f)));
let needing = 0, NEEDS_ANSWER = null, TOY_ANSWER = null;
{
  console.log = console.warn = () => {};             // prolog.js is chatty
  const w = await boot(whole);
  TOY_ANSWER = await w.ask(TOY);
  for (const [name, request] of Object.entries(HELD_OUT)) {
    const s = await boot(first, second);             // fresh: each meets an unloaded file
    const want = await w.ask(request);
    check(await s.ask(request) === want && want, name, s.deferredCalls.length ? 'needed the deferred file' : '');
    if (s.deferredCalls.length) needing++;
    if (request === NEEDS) {
      NEEDS_ANSWER = want;
      check(s.deferredCalls.length > 0, 'the browser cases\' input needs the deferred file (if not, pick another)');
    }
  }
  console.log = say;
}
check(needing >= 2, 'held-out inputs reach the deferred file', `${needing} of ${Object.keys(HELD_OUT).length}`);
const fnTables = (m, k) => WebAssembly.Module[k](m).filter((x) => x.kind === 'table').length;
check(fnTables(first, 'exports') === 1 && fnTables(second, 'imports') === 1, 'one shared function table');

// --- server -------------------------------------------------------------------
// /<path>/client/... and /<path>/sdk/... for any path, so the page can live
// under a sub-path. `faults`: what to do with each request for the deferred
// file, in turn; the last entry repeats.
const manifest = JSON.parse(readFileSync(path.join(CLIENT, 'build-manifest.json'), 'utf8'));
const entry = manifest.artifacts['swipl-web.deferred.wasm'];
check(entry?.deferred === true && /^swipl-web\.[0-9a-f]{12}\.wasm$/.test(entry.hashed)
      && Object.values(manifest.artifacts).filter((a) => a.deferred).length === 1, 'manifest marks the deferred file, and only it');
const LIMITS = [['const DEFERRED_STALL_MS = 10000;', 'const DEFERRED_STALL_MS = 1500;'], ['const DEFERRED_SYNC_MS = 60000;', 'const DEFERRED_SYNC_MS = 2500;']];
const TYPES = { '.js': 'text/javascript', '.mjs': 'text/javascript', '.wasm': 'application/wasm', '.html': 'text/html' };
const CSP = "default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; worker-src 'self'; connect-src 'self'";
let faults = ['ok'], shortLimits = false, csp = null, hits = [];
const server = http.createServer(async (req, res) => {
  if (req.url === '/favicon.ico') { res.writeHead(204); res.end(); return; }
  const [, at] = new URL(req.url, 'http://x').pathname.match(/((?:client|sdk)\/[^/]+|page\.html)$/) ?? [];
  const head = { ...(csp ? { 'Content-Security-Policy': csp } : {}), 'Cache-Control': /\.[0-9a-f]{12}\./.test(at) ? 'public, max-age=31536000, immutable' : 'no-cache' };
  if (at === 'page.html') { res.writeHead(200, { ...head, 'Content-Type': 'text/html' }); res.end('<!doctype html><title>split</title>'); return; }
  const file = at && path.join(WASM_ROOT, at);
  if (!file || !existsSync(file)) { res.writeHead(404); res.end(); return; }
  let body = readFileSync(file);
  head['Content-Type'] = TYPES[path.extname(file)] ?? 'application/octet-stream';
  if (at === 'client/worker.js' && shortLimits) {
    let text = body.toString();
    for (const [a, b] of LIMITS) { if (text.split(a).length !== 2) { say(`  FAIL  worker.js no longer has "${a}"`); process.exit(1); } text = text.replace(a, b); }
    body = Buffer.from(text);
  }
  if (path.basename(file) === entry.hashed) {
    const fault = faults[Math.min(hits.length, faults.length - 1)];
    hits.push(performance.now());
    if (fault !== 'ok' && fault !== 'slow') head['Cache-Control'] = 'no-store';
    if (fault === 'missing') { res.writeHead(404); res.end(); return; }
    // (after some data: Chrome itself retries a connection lost before that)
    if (fault === 'dropped') { res.writeHead(200, { ...head, 'Content-Length': body.length }); res.write(body.subarray(0, 1000)); setTimeout(() => req.socket.destroy(), 100); return; }
    if (fault === 'stalled') { res.writeHead(200, { ...head, 'Content-Length': body.length }); res.write(body.subarray(0, 1000)); return; }
    if (fault === 'truncated') body = body.subarray(0, body.length >> 1);
    if (fault === 'a web page') { head['Content-Type'] = 'text/html'; body = Buffer.from('<!doctype html>not found'); }
    if (fault === 'another module') body = Buffer.from([0, 0x61, 0x73, 0x6d, 1, 0, 0, 0]);
    if (fault === 'slow') {                          // 4 s in all, never 1.5 s without data
      res.writeHead(200, { ...head, 'Content-Length': body.length });
      for (let i = 0; i < 8; i++) { res.write(body.subarray(Math.floor(body.length * i / 8), Math.floor(body.length * (i + 1) / 8))); await sleep(500); }
      res.end();
      return;
    }
  }
  res.writeHead(200, head);
  res.end(body);
});
await new Promise((r) => server.listen(0, '127.0.0.1', r));
const ORIGIN = `http://127.0.0.1:${server.address().port}`;

// --- browser -----------------------------------------------------------------
const browser = await chromium.launch({ channel: 'chrome', headless: true, args: ['--no-sandbox'] });
async function open(options = {}) {
  faults = options.faults ?? ['ok']; shortLimits = options.shortLimits ?? false; csp = options.csp ?? null; hits = [];
  const context = await browser.newContext();        // its own HTTP cache
  const page = await context.newPage();
  page.warnings = [];
  page.on('console', (m) => page.warnings.push(m.text()));
  await page.goto(`${ORIGIN}${options.under ?? ''}/page.html`);
  return page;
}
// One raw worker, warmed: ask(request) -> the answer, or { workerError }
const startWorker = (page) => page.evaluate(async () => {
  const w = new Worker('./client/worker.js');
  let n = 0, settle = null;
  w.onerror = (e) => { settle?.({ workerError: e.message }); };
  w.onmessage = (e) => { if (e.data.type === 'response' || e.data.type === 'warmed') settle?.(e.data.envelope); };
  const send = (message) => new Promise((resolve) => { settle = resolve; w.postMessage(message); setTimeout(() => resolve({ timeout: true }), 30000); });
  window.ask = ({ verb, params }) => send({ type: 'request', request: { v: 1, id: `r${++n}`, verb, params } });
  await send({ type: 'warm' });
});
const sorted = (v) => Array.isArray(v) ? v.map(sorted)
  : v && typeof v === 'object' ? Object.fromEntries(Object.keys(v).filter((k) => k !== 'id').sort().map((k) => [k, sorted(v[k])])) : v;
const same = (envelope, json) => JSON.stringify(sorted(envelope)) === JSON.stringify(sorted(JSON.parse(json)));
const ask = (page, request) => page.evaluate((r) => window.ask(r), request);
const deferredState = (page) => page.workers()[0].evaluate(() => ({
  loaded: deferred.loaded, tries: deferred.tries,
  onDemand: performance.getEntriesByName('xws:deferred-on-demand').length, inBackground: performance.getEntriesByName('xws:deferred-loaded').length,
}));
const LOST = /swipl-web\.deferred\.wasm could not be loaded/;

say('\nloading the deferred file (Chrome)');
{
  const page = await open();
  await startWorker(page);
  const a = await ask(page, NEEDS), s = await deferredState(page);
  check(same(a, NEEDS_ANSWER) && hits.length === 1 && s.onDemand === 1, 'an early request that needs it: right answer, one download', JSON.stringify(s));
  check(same(await ask(page, TOY), TOY_ANSWER), 'the engine goes on answering');
  await sleep(3600);
  check(hits.length === 1 && !page.warnings.length, 'not downloaded again when idle', page.warnings.join(' | '));
  await page.context().close();
}
{
  const page = await open();
  await startWorker(page);
  await sleep(3500);
  check(hits.length === 0, 'a warmed engine that got no request does not load it');
  await ask(page, TOY);
  await sleep(2000);
  const a = await ask(page, TOY), replied = performance.now();
  await sleep(2300);
  check(hits.length === 0, 'a request resets the idle wait');
  await sleep(1700);
  const s = await deferredState(page), waited = hits[0] - replied;
  check(hits.length === 1 && s.inBackground === 1 && waited > 2800 && waited < 3600, 'loaded about 3 s after the last reply', `${Math.round(waited)} ms`);
  const b = await ask(page, NEEDS), t = await deferredState(page);
  check(same(a, TOY_ANSWER) && same(b, NEEDS_ANSWER) && hits.length === 1 && t.onDemand === 0, 'a request that needs it then finds it loaded');
  await page.context().close();
}
{
  const page = await open({ faults: ['slow'], shortLimits: true });
  await startWorker(page);
  await ask(page, TOY);
  await sleep(7800);
  check((await deferredState(page)).loaded && !page.warnings.length, 'a slow download that keeps moving is not cut off', page.warnings.join(' | '));
  await page.context().close();
}
{
  const page = await open({ faults: ['slow'] });
  await startWorker(page);
  await ask(page, TOY);
  while (!hits.length) await sleep(50);
  await sleep(700);
  const t0 = performance.now(), a = await ask(page, NEEDS), s = await deferredState(page);
  check(same(a, NEEDS_ANSWER) && s.loaded, 'needed while the background download is under way: right answer',
        `after ${Math.round(performance.now() - t0)} ms, ${hits.length} download(s)`);
  await sleep(300);
  check(!page.warnings.length, 'and no warning', page.warnings.join(' | '));
  await page.context().close();
}

say('\na deferred file that cannot be loaded (Chrome)');
for (const fault of ['missing', 'dropped', 'truncated', 'a web page', 'another module', 'stalled']) {
  let page = await open({ faults: [fault], shortLimits: true });
  await startWorker(page);
  const t0 = performance.now(), a = await ask(page, NEEDS);
  check(LOST.test(a.workerError ?? ''), `${fault}: needed early: worker error, no answer`, `${a.workerError ?? JSON.stringify(a)} (${Math.round(performance.now() - t0)} ms)`);
  await page.context().close();

  // The background load fails; the engine works on; the file is back when needed.
  page = await open({ faults: [fault, 'ok'], shortLimits: true });
  await startWorker(page);
  await ask(page, TOY);
  await sleep(fault === 'stalled' ? 5200 : 3700);
  const warned = page.warnings.filter((w) => /background load failed/.test(w)).length;
  const b = await ask(page, TOY), c = await ask(page, NEEDS);
  if (fault === 'another module')                    // it links, so nothing shows until a function is missing
    check(same(b, TOY_ANSWER) && LOST.test(c.workerError ?? ''), `${fault}: loaded in the background: ordinary work goes on, then a worker error`, c.workerError);
  else
    check(warned === 1 && same(b, TOY_ANSWER) && same(c, NEEDS_ANSWER) && hits.length === 2, `${fault}: failed background load: warns, ordinary work goes on, loaded when needed`,
          `${warned} warning(s), ${hits.length} downloads`);
  await page.context().close();

  // SDK: the failing request rejects, the queued one and later ones are served
  page = await open({ faults: [fault, 'ok'], shortLimits: true });
  const r = await page.evaluate(async ([needs, toy]) => {
    const { createCrosswordsmith } = await import('./sdk/crosswordsmith.mjs');
    // The facade has no way to send a bad verb, so rename one on its way out.
    const post = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (m) { if (m.request?.params?.needs) m.request.verb = needs.verb; return post.call(this, m); };
    const cw = await createCrosswordsmith({ assetBaseUrl: './client/' });
    const out = (p) => p.then((v) => v, (e) => ({ rejected: e.message }));
    const [a, b] = await Promise.all([out(cw.arrange({ needs: true })), out(cw.arrange(toy.params))]);
    const c = await out(cw.arrange({ needs: true }));
    cw.dispose();
    return { a, b, c };
  }, [NEEDS, TOY]);
  check(/^engine worker error: .*could not be loaded/.test(r.a.rejected ?? '') && same(r.b, TOY_ANSWER) && r.c.error?.type === 'unknown_verb',
        `${fault}: SDK rejects that request, serves the queued one, and a later one that needs the file`, r.a.rejected ?? JSON.stringify(r.a));
  await page.context().close();
}

say('\ncancel, spare engine, hosting (Chrome)');
{
  const page = await open({ faults: ['stalled', 'ok'] });
  const r = await page.evaluate(async ([needs, toy]) => {
    const { createCrosswordsmith } = await import('./sdk/crosswordsmith.mjs');
    const post = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (m) { if (m.request?.params?.needs) m.request.verb = needs.verb; return post.call(this, m); };
    const cw = await createCrosswordsmith({ assetBaseUrl: './client/' });
    await cw.arrange(toy.params);
    const stop = new AbortController();
    const p = cw.arrange({ needs: true }, { signal: stop.signal }).then(() => 'answered', (e) => e.name);
    await new Promise((r) => setTimeout(r, 1000));
    const t0 = performance.now();
    stop.abort();
    const cancelled = await p, ms = performance.now() - t0;
    const next = await cw.arrange(toy.params), recoveredMs = performance.now() - t0;
    return { cancelled, ms, next, recoveredMs };
  }, [NEEDS, TOY]);
  check(r.cancelled === 'CancelledError' && r.ms < 100 && same(r.next, TOY_ANSWER) && r.recoveredMs < 3000, 'cancelling during a stalled on-demand load is prompt, and the next request is served', `${Math.round(r.recoveredMs)} ms`);
  hits = []; faults = ['ok'];
  await sleep(4000);
  check(page.workers().length === 2 && hits.length === 1, 'active + spare engine: one download between them', `${page.workers().length} workers, ${hits.length} download(s)`);
  await page.context().close();
}
{
  const page = await open({ under: '/some/deep/path', csp: CSP });
  await startWorker(page);
  await ask(page, TOY);
  await sleep(3700);
  const s = await deferredState(page);
  await page.reload();
  await startWorker(page);
  hits = [];
  const a = await ask(page, NEEDS), t = await deferredState(page);
  check(s.inBackground === 1 && same(a, NEEDS_ANSWER) && t.onDemand === 1 && !page.warnings.length, 'strict CSP under a sub-path: both ways of loading work', page.warnings.join(' | '));
  check(hits.length === 0, 'on demand on a later visit: from the HTTP cache');
  await page.context().close();
}

await browser.close();
server.closeAllConnections();
server.close();
say(`\n${failed ? `split-probe FAILED (${failed})` : 'split-probe OK'}`);
process.exit(failed ? 1 : 0);
