// headless.mjs — end-to-end browser test for the crosswordsmith SDK facade.
//
// Drives the real harness page (wasm/client/harness.html — the first
// createCrosswordsmith() consumer) in headless Chrome (system Chrome via
// Playwright's `channel: 'chrome'` — no browser download):
//
//   smoke        the page's own auto-solve renders a placed 5×5 grid
//   envelope     id/verb/v echo + a typed validation error (never the
//                generic "no layout" masquerade)
//   determinism  seed:42 twice through the same facade → identical results,
//                seed provenance in diagnostics
//   concurrency  two overlapping arrange() calls each resolve to THEIR OWN
//                result (id-correlated single-flight queue)
//   cancel       abort an in-flight heavy solve → prompt CancelledError +
//                the promoted warm spare serves the next request; abort a
//                QUEUED request → only it rejects, the in-flight one lands
//   fill         in-memory grid + dictionary text -> canonical layout, then
//                lint/export composition
//   capabilities engine-sourced verb list
//   start-up timing  a raw worker's warmed reply carries every phase mark,
//                in order, and the worker still serves a request
//   asset names  the stamped worker.js loads the hashed set with no
//                build-manifest.json fetch; unstamped worker.src.js falls
//                back to the plain names; the manifest's hashed worker matches
//                its file and boots through the facade's workerUrl option
//
// Prereq: a server for the wasm/ tree on $URL's origin (sdk/ and client/ are
// siblings, so the web root must be wasm/):
//   ( cd wasm && python3 -m http.server 8080 )
// and Playwright installed here (see wasm/README.md "Test"):
//   ( cd wasm/test && PLAYWRIGHT_SKIP_BROWSER_DOWNLOAD=1 npm install )
// Run:  node wasm/test/headless.mjs

import { chromium } from 'playwright';
// HEAVY (36 words) completes; ENDLESS is still running whenever it is aborted
// under wasm — long enough to cancel mid-flight.
import { HEAVY, ENDLESS } from './heavy_words.mjs';

const url = process.env.URL || 'http://127.0.0.1:8080/client/harness.html';

const browser = await chromium.launch({ channel: 'chrome', headless: true, args: ['--no-sandbox'] });
const page = await browser.newPage();

const logs = [];
page.on('console', m => logs.push(`[console.${m.type()}] ${m.text()}`));
page.on('pageerror', e => logs.push(`[pageerror] ${e.message}`));
page.on('requestfailed', r => logs.push(`[reqfail] ${r.url()} :: ${r.failure()?.errorText}`));
page.on('response', r => { if (r.status() >= 400) logs.push(`[HTTP ${r.status()}] ${r.url()}`); });

const fails = [];
const check = (cond, name, detail = '') => {
  console.log(`  ${cond ? 'PASS' : 'FAIL'}  ${name}${detail ? `  ${detail}` : ''}`);
  if (!cond) fails.push(name);
};

console.log(`navigating to ${url} …`);
await page.goto(url, { waitUntil: 'load' });

// --- smoke: the page's own auto-solve (first load pays wasm + state) ---------
await page.waitForFunction(() => {
  const s = document.getElementById('status')?.textContent || '';
  return /placed|error|failure/.test(s);
}, { timeout: 120000 });
const status = await page.textContent('#status');
const grid = await page.textContent('#grid');
console.log('\nsmoke (harness auto-solve):');
check(/placed 5 words on 5×5/.test(status), 'smoke solve', JSON.stringify(status));
check(grid.trim().length > 0, 'grid rendered');

// --- facade scenarios through window.harness.cw ------------------------------
const r = await page.evaluate(async ({ HEAVY, ENDLESS }) => {
  const toy = (extra = {}) => ({
    clues: [{ answer: 'CAT' }, { answer: 'CAR' }, { answer: 'ARC' },
            { answer: 'RAT' }, { answer: 'TAR' }],
    size: 5, ...extra,
  });
  const heavy = { clues: HEAVY.map(a => ({ answer: a })), size: 15 };
  const endless = { clues: ENDLESS.map(a => ({ answer: a })), size: 15 };
  const fillInput = {
    grid: { name: 'fill-3', size: 3, mask: ['...', '...', '...'] },
    dictionary: 'CAT\nCOW\nORE\nARE\nWED\nTED\nDOG\nEAR\nEAT\nTEA\nATE\nTOE\nOWE\nOWL\nROW\nRAW\nWAR\nART\nRAT\nTAR\nERA\nORB\nSUN\nRUN\nICE\nACE\nAGE\nEGG\nELF\nEVE\nEYE\n',
  };
  const cw = await window.harness.boot();
  const out = {};

  // envelope echo + typed validation
  const ok = await cw.arrange(toy());
  out.echo = { status: ok.status, verb: ok.verb, v: ok.v, idIsString: typeof ok.id === 'string' };
  const bad = await cw.arrange(toy({ seed: -1 }));
  out.validation = {
    status: bad.status,
    type: bad.status === 'error' ? bad.error.type : null,
    masquerade: bad.status === 'error' && /no layout/i.test(bad.error.message),
  };

  // determinism + seed provenance through the same facade instance
  const s1 = await cw.arrange(toy({ seed: 42 }));
  const s2 = await cw.arrange(toy({ seed: 42 }));
  out.determinism = {
    bothSuccess: s1.status === 'success' && s2.status === 'success',
    identical: JSON.stringify(s1.result) === JSON.stringify(s2.result),
    provenance: s1.status === 'success' && s1.result.diagnostics.arrange.seed === 42,
  };

  // concurrency: overlapping calls, distinguishable results, routed by id
  const [c1, c2] = await Promise.all([
    cw.arrange(toy()),                    // 5×5
    cw.arrange(toy({ size: 7 })),         // 7×7
  ]);
  out.concurrency = {
    bothSuccess: c1.status === 'success' && c2.status === 'success',
    ownResults: c1.result?.gridLength === 5 && c2.result?.gridLength === 7,
    distinctIds: c1.id !== c2.id,
  };

  // cancel a QUEUED request: heavy in-flight, toy queued+aborted; the heavy
  // one must still land (only the aborted promise dies)
  {
    const ctrl = new AbortController();
    const heavyP = cw.arrange(heavy);
    const queuedP = cw.arrange(toy(), { signal: ctrl.signal });
    setTimeout(() => ctrl.abort(), 50);
    const queued = await queuedP.then(
      () => ({ rejected: false }),
      (e) => ({ rejected: true, name: e.name }));
    const heavyRes = await heavyP;
    out.cancelQueued = {
      queuedCancelled: queued.rejected && queued.name === 'CancelledError',
      heavyLanded: heavyRes.status === 'success' && heavyRes.result.words.length === 36,
    };
  }

  // fill completes the four-verb constructor spine. Its result is the same
  // canonical layout core, so it feeds lint/export verbatim.
  {
    const fill = await cw.fill(fillInput);
    const lint = await cw.lint({ layout: fill.result, profile: 'american' });
    const ipuz = await cw.export({ layout: fill.result, to: 'ipuz' });
    const bad = await cw.fill({ ...fillInput, budget: 0 });
    out.fill = {
      ok: fill.status === 'success' && fill.result.gridLength === 3
        && fill.result.words.length === 6,
      verbEcho: fill.verb === 'fill',
      composes: lint.status === 'success' && ipuz.status === 'success',
      badBudgetTyped: bad.status === 'error' && bad.error.type === 'validation',
    };
  }

  // cancel IN-FLIGHT: heavy solve aborted mid-search → prompt rejection +
  // the promoted spare serves the follow-up
  {
    const ctrl = new AbortController();
    const heavyP = cw.arrange(endless, { signal: ctrl.signal });
    await new Promise(res => setTimeout(res, 300));   // let it get going
    const t0 = performance.now();
    ctrl.abort();
    const inflight = await heavyP.then(
      () => ({ rejected: false }),
      (e) => ({ rejected: true, name: e.name, ms: performance.now() - t0 }));
    const after = await cw.arrange(toy());
    out.cancelInflight = {
      cancelled: inflight.rejected && inflight.name === 'CancelledError',
      promptMs: Math.round(inflight.ms ?? -1),
      recovered: after.status === 'success' && after.result.words.length === 5,
    };
  }

  // lint + export ride the same spine: arrange -> lint the result -> export it
  {
    const a = await cw.arrange(toy());
    const lint = await cw.lint({ layout: a.result, profile: 'american' });
    const ipuz = await cw.export({ layout: a.result, to: 'ipuz' });
    const exolve = await cw.export({ layout: a.result, to: 'exolve' });
    const badProfile = await cw.lint({ layout: a.result, profile: 'bogus' });
    out.lintExport = {
      lintOk: lint.status === 'success'
        && ['PASS', 'WARN', 'FAIL'].includes(lint.result.verdict)
        && lint.result.words.length === 5,
      verbEcho: lint.verb === 'lint' && ipuz.verb === 'export',
      ipuzOk: ipuz.status === 'success' && ipuz.result.version === 'http://ipuz.org/v2',
      exolveOk: exolve.status === 'success' && exolve.result.format === 'text'
        && exolve.result.body.startsWith('exolve-begin'),
      badProfileTyped: badProfile.status === 'error' && badProfile.error.type === 'validation',
    };
  }

  // capabilities: engine-sourced
  const caps = await cw.capabilities();
  out.capabilities = {
    hasArrange: caps.verbs.includes('arrange'),
    hasLint: caps.verbs.includes('lint'),
    hasExport: caps.verbs.includes('export'),
    hasFill: caps.verbs.includes('fill'),
    swipl: caps.engine.swipl,
  };

  // randomSeed hygiene: integers in [0, 1e9]
  out.seedHygiene = Array.from({ length: 1000 }, window.harness.randomSeed)
    .every(n => Number.isInteger(n) && n >= 0 && n <= 1_000_000_000);

  return out;
}, { HEAVY, ENDLESS });

console.log('\nenvelope:');
check(r.echo.status === 'success' && r.echo.verb === 'arrange' && r.echo.v === 1 && r.echo.idIsString,
      'id/verb/v echo', JSON.stringify(r.echo));
check(r.validation.status === 'error' && r.validation.type === 'validation' && !r.validation.masquerade,
      'typed validation (no masquerade)', JSON.stringify(r.validation));

console.log('\ndeterminism:');
check(r.determinism.bothSuccess && r.determinism.identical, 'seed:42 ×2 identical');
check(r.determinism.provenance, 'seed provenance in diagnostics');

console.log('\nconcurrency:');
check(r.concurrency.bothSuccess && r.concurrency.ownResults && r.concurrency.distinctIds,
      'overlapping calls get their own results', JSON.stringify(r.concurrency));

console.log('\ncancel:');
check(r.cancelQueued.queuedCancelled && r.cancelQueued.heavyLanded,
      'queued abort: only the aborted promise dies', JSON.stringify(r.cancelQueued));
check(r.cancelInflight.cancelled && r.cancelInflight.recovered,
      'in-flight abort: CancelledError + spare recovers',
      `(rejected in ${r.cancelInflight.promptMs}ms)`);
check(r.cancelInflight.promptMs >= 0 && r.cancelInflight.promptMs < 1500,
      'in-flight abort is prompt', `${r.cancelInflight.promptMs}ms`);

console.log('\nlint + export (the spine generalises):');
check(r.lintExport.lintOk && r.lintExport.verbEcho, 'arrange -> lint composition', JSON.stringify(r.lintExport));
check(r.lintExport.ipuzOk, 'export to ipuz (v2 document)');
check(r.lintExport.exolveOk, 'export to exolve ({format:"text", body})');
check(r.lintExport.badProfileTyped, 'bad profile -> typed validation');

console.log('\nfill (the four-verb spine):');
check(r.fill.ok && r.fill.verbEcho, 'in-memory fill -> canonical layout', JSON.stringify(r.fill));
check(r.fill.composes, 'fill -> lint/export composition');
check(r.fill.badBudgetTyped, 'bad fill budget -> typed validation');

console.log('\ncapabilities:');
check(r.capabilities.hasArrange && r.capabilities.hasLint && r.capabilities.hasExport
      && r.capabilities.hasFill,
      'engine-sourced verb list', JSON.stringify(r.capabilities));

console.log('\nseed hygiene:');
check(r.seedHygiene, 'randomSeed() ∈ [0, 1e9] integers');

// --- start-up timing: the warmed reply carries every phase mark --------------
// worker.js's marks hang off Emscripten/SWI hooks (preRun, the wrapped
// onRuntimeInitialized, monitorRunDependencies). An engine bump that changes
// when those run would silently drop or reorder marks, so check the exact set
// and order on a raw worker, then that the same worker still serves a request.
// The same runs pin the asset-name path: the deployable (stamped) worker.js
// loads the hashed set and never fetches build-manifest.json, and the
// unstamped source (worker.src.js, a hand-staged dev dir's worker) still
// boots from the plain names.
// state-request fires at worker start (the saved state's download is started
// before importScripts); state-fetched is where preRun has written its bytes
// into the file system, which always precedes `data` (the last run
// dependency released). The app is part of the state PL_initialise boots
// from, so there is no consult phase after `runtime`.
const STARTUP_MARKS = ['start', 'state-request', 'engine-js', 'boot', 'wasm',
  'state-fetched', 'data', 'prolog-init', 'pl-initialised', 'runtime'];
// Requests seen from here on (Chromium reports a dedicated worker's requests
// to its page; the positive checks below keep that from passing vacuously).
let seen = [];
page.on('request', (req) => seen.push(new URL(req.url()).pathname));
const bootRawWorker = (script) => page.evaluate(async (script) => {
  const w = new Worker(script);
  const next = (type) => new Promise((resolve) => {
    w.onmessage = (ev) => { if (ev.data.type === type) resolve(ev.data); };
  });
  const warmed = next('warmed');
  w.postMessage({ type: 'warm' });
  const { timing } = await warmed;
  const resp = next('response');
  w.postMessage({ type: 'request', request: { v: 1, id: 't', verb: 'capabilities', params: {} } });
  const { envelope } = await resp;
  w.terminate();
  return { timing, served: envelope.status === 'success' };
}, script);

seen = [];
const timing = await bootRawWorker('./worker.js');
const stampedRequests = seen;
const markNames = Object.keys(timing.timing?.marks || {});
const markTimes = Object.values(timing.timing?.marks || {});
console.log('\nstart-up timing (warmed reply):');
check(typeof timing.timing?.timeOrigin === 'number' && timing.timing.timeOrigin > 0,
      'timing.timeOrigin is the worker clock origin');
check(JSON.stringify(markNames) === JSON.stringify(STARTUP_MARKS),
      'all phase marks, in phase order', JSON.stringify(markNames));
check(markTimes.every((t, i) => typeof t === 'number' && (i === 0 || t >= markTimes[i - 1])),
      'mark times non-decreasing', JSON.stringify(timing.timing?.marks));
check(timing.served, 'the marked worker still serves a request');

console.log('\nasset names (stamped worker.js vs unstamped worker.src.js):');
const HASHED_WASM = /\/client\/swipl-web\.[0-9a-f]{12}\.wasm$/;
// The facade's spare may be (re)warming in this window too, so this only
// proves worker requests are observed here (the negative check below is then
// meaningful); the names this worker uses are checked statically next.
check(stampedRequests.some((p) => HASHED_WASM.test(p)),
      'worker requests are observed (hashed wasm seen)', JSON.stringify(stampedRequests));
check(!stampedRequests.some((p) => p.endsWith('/build-manifest.json')),
      'no worker fetches build-manifest.json');
const stamp = await page.evaluate(async () => {
  const [src, manifest] = await Promise.all([
    fetch('./worker.js', { cache: 'no-store' }).then((r) => r.text()),
    fetch('./build-manifest.json', { cache: 'no-store' }).then((r) => r.json()),
  ]);
  const line = src.split('\n').find((l) => l.startsWith('const ASSET_NAMES = '));
  const want = Object.fromEntries(
    Object.entries(manifest.artifacts).map(([name, a]) => [name, a.hashed]));
  const got = line && JSON.parse(line.slice('const ASSET_NAMES = '.length, -1));
  return { ok: !!got && JSON.stringify(Object.entries(got).sort())
                       === JSON.stringify(Object.entries(want).sort()), line };
});
check(stamp.ok, 'worker.js is stamped with exactly the manifest\'s hashed names', stamp.line || '(no ASSET_NAMES line)');
seen = [];
const unstamped = await bootRawWorker('./worker.src.js');
const unstampedRequests = seen;
check(unstamped.served && unstampedRequests.includes('/client/swipl-web.wasm')
      && !unstampedRequests.some((p) => HASHED_WASM.test(p)),
      'unstamped worker.src.js boots from the plain names', JSON.stringify(unstampedRequests));

// The hashed worker (manifest "worker" record): a comment-stripped copy of
// worker.js under a content-hashed name, for consumers that serve it immutable
// and pass it as the facade's workerUrl. Statically: the record matches the
// file, and its code is worker.js's minus whole-line comments and blank lines.
// Through the facade: workerUrl boots that worker (and not worker.js) and the
// instance serves requests.
console.log('\nhashed worker (manifest "worker" record, facade workerUrl):');
const hashedWorker = await page.evaluate(async () => {
  const manifest = await fetch('./build-manifest.json', { cache: 'no-store' }).then((r) => r.json());
  const rec = manifest.worker;
  if (!rec) return { rec: null };
  const [buf, plain] = await Promise.all([
    fetch('./' + rec.hashed, { cache: 'no-store' }).then((r) => r.arrayBuffer()),
    fetch('./worker.js', { cache: 'no-store' }).then((r) => r.text()),
  ]);
  const sha = [...new Uint8Array(await crypto.subtle.digest('SHA-256', buf))]
    .map((b) => b.toString(16).padStart(2, '0')).join('');
  const code = (t) => t.split('\n').filter((l) => l.trim() && !l.trim().startsWith('//'));
  const text = new TextDecoder().decode(buf);
  return { rec, sha, bytes: buf.byteLength,
           sameCode: JSON.stringify(code(text)) === JSON.stringify(code(plain)),
           smaller: buf.byteLength < new TextEncoder().encode(plain).length };
});
check(!!hashedWorker.rec && /^worker\.[0-9a-f]{12}\.js$/.test(hashedWorker.rec.hashed)
      && hashedWorker.rec.hashed.slice(7, 19) === hashedWorker.sha.slice(0, 12),
      'manifest names a content-hashed worker', JSON.stringify(hashedWorker.rec));
check(hashedWorker.rec?.sha256 === hashedWorker.sha && hashedWorker.rec?.bytes === hashedWorker.bytes,
      'its sha256 and bytes match the served file', JSON.stringify([hashedWorker.sha, hashedWorker.bytes]));
check(hashedWorker.sameCode && hashedWorker.smaller,
      'it is worker.js minus comments (same code lines, smaller)');
seen = [];
const viaWorkerUrl = await page.evaluate(async (workerUrl) => {
  const cw = await window.harness.createCrosswordsmith({ workerUrl, sparePolicy: 'lazy' });
  try {
    const caps = await cw.capabilities();
    const r = await cw.arrange({ clues: [{ answer: 'CAT' }, { answer: 'CAR' },
      { answer: 'ARC' }, { answer: 'RAT' }, { answer: 'TAR' }] });
    return { verbs: caps.verbs, status: r.status };
  } finally { cw.dispose(); }
}, hashedWorker.rec?.hashed);
const workerUrlRequests = seen;
check(workerUrlRequests.includes('/client/' + hashedWorker.rec?.hashed)
      && !workerUrlRequests.includes('/client/worker.js'),
      'facade workerUrl boots the hashed worker, not worker.js',
      JSON.stringify(workerUrlRequests.filter((p) => /worker/.test(p))));
check(Array.isArray(viaWorkerUrl.verbs) && viaWorkerUrl.verbs.includes('arrange')
      && ['success', 'failure'].includes(viaWorkerUrl.status),
      'the hashed worker serves capabilities and arrange', JSON.stringify(viaWorkerUrl));

// A Prolog load error or warning in the page logs (for example a library missing
// from wasm/build/preload-profile.txt: source_sink ... does not exist) does not
// break a solve on its own, so the checks above can pass. Fail on it explicitly.
const prologNoise = logs.filter((l) => /\] (ERROR|Warning):|source_sink/.test(l));
console.log('\npage logs:');
check(prologNoise.length === 0, 'no Prolog ERROR/Warning in page logs',
      prologNoise.length ? prologNoise[0] : '');

if (logs.length) { console.log('\n===== PAGE LOGS ====='); console.log(logs.join('\n')); }
await browser.close();

if (fails.length) {
  console.log(`\nheadless FAILED (${fails.length}): ${fails.join(', ')}`);
  process.exit(1);
}
console.log('\nheadless OK');
process.exit(0);
