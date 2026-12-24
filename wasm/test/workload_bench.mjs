// workload_bench.mjs - solving speed in the browser across varied use.
//
// payload_bench.mjs measures first load with a toy solve. This measures what
// other consumers do: a large arrange, dictionary fills, a lint, and repeated
// solves on one engine (wasm/README.md, "Design rule: no single consumer").
//
//   node wasm/test/workload_bench.mjs [--samples N] [--only NAME,...] [--json]
//                                     [--allow-battery] [CLIENT_DIR ...]
//
// CLIENT_DIR defaults to wasm/client; it needs worker.js and the engine files
// it names. With several, samples are interleaved (alternating order), each is
// compared with the first, and differing results fail the run.
//
// Each sample is a fresh Chrome process and one raw worker, warmed first, so
// engine start-up is reported separately (readyMs) and never in a workload.
// Times run from posting the request to receiving the reply. Reporting-only.

import { createHash } from 'node:crypto';
import { existsSync, readFileSync, statSync } from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { HEAVY } from './heavy_words.mjs';
import { powerState, waitForQuiet } from './power_state.mjs';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const FIXTURES = path.resolve(HERE, '../../fixtures');
const fail = (msg) => { console.error(`workload_bench FAILED: ${msg}`); process.exit(1); };

// --- args ---------------------------------------------------------------------
let samples = 5, only = null, json = false, allowBattery = false;
const dirs = [];
for (let i = 2; i < process.argv.length; i++) {
  const a = process.argv[i];
  if (a === '--samples') {
    samples = Number(process.argv[++i]);
    if (!Number.isInteger(samples) || samples < 1) fail('--samples needs a positive integer');
  } else if (a === '--only') only = (process.argv[++i] ?? '').split(',');
  else if (a === '--json') json = true;
  else if (a === '--allow-battery') allowBattery = true;
  else if (a.startsWith('--')) fail(`unknown option ${a}`);
  else dirs.push(path.resolve(a));
}
if (!dirs.length) dirs.push(path.resolve(HERE, '../client'));
for (const d of dirs) if (!existsSync(path.join(d, 'worker.js'))) fail(`no worker.js in ${d}`);

const refuseBattery = () => {
  const p = powerState();
  if (p.mains === false && !allowBattery) fail(`on battery (${p.source} offline): plug in, or pass --allow-battery`);
  return p;
};
const power = refuseBattery();

// --- workloads ------------------------------------------------------------------
// Each is a list of requests sent in turn to one engine; the time is the total.
// Generic fixtures only, never one consumer's words.
const clues = (words) => words.map((answer) => ({ answer }));
const text = (f) => readFileSync(path.join(FIXTURES, f), 'utf8');
const TOY = clues(['CAT', 'CAR', 'ARC', 'RAT', 'TAR']);
const fill = (grid, dict) => ({ verb: 'fill', params: { grid: JSON.parse(text(grid)), dictionary: text(dict) } });
const WORKLOADS = {
  'arrange-small': [{ verb: 'arrange', params: { clues: TOY, size: 5 } }],
  'arrange-large': [{ verb: 'arrange', params: { clues: clues(HEAVY), size: 15 } }],
  'fill-13-50k': [fill('fill_grid_13a.json', 'dict/enable_50k.txt')],
  'fill-17-50k': [fill('fill_grid_17a.json', 'dict/enable_50k.txt')],
  // Engines older than DP-11 answer resource_exhausted: the list outgrows their
  // 256 MB stack limit.
  'fill-13-173k': [fill('fill_grid_13a.json', 'dict/enable1.txt')],
  'lint': [{ verb: 'lint', params: { layout: JSON.parse(text('styled_layout.json')), profile: 'toc' } }],
  'arrange-repeat-10': Array.from({ length: 10 }, (_, seed) =>
    ({ verb: 'arrange', params: { clues: TOY, size: 9, seed } })),
};
for (const n of only ?? []) if (!WORKLOADS[n]) fail(`unknown workload ${n} (have: ${Object.keys(WORKLOADS).join(', ')})`);
const names = only ?? Object.keys(WORKLOADS);

// --- server -----------------------------------------------------------------------
const MIME = { '.js': 'text/javascript', '.wasm': 'application/wasm', '.json': 'application/json' };
function serve(dir) {
  const server = http.createServer((req, res) => {
    const name = decodeURIComponent(new URL(req.url, 'http://x').pathname).slice(1);
    if (name === 'bench.html') {
      res.writeHead(200, { 'Content-Type': 'text/html' });
      res.end('<!doctype html><title>bench</title>');
      return;
    }
    const f = path.join(dir, name);
    if (!f.startsWith(dir + path.sep) || !existsSync(f) || !statSync(f).isFile()) { res.writeHead(404); res.end(); return; }
    res.writeHead(200, { 'Content-Type': MIME[path.extname(f)] ?? 'application/octet-stream' });
    res.end(readFileSync(f));
  });
  return new Promise((resolve) => server.listen(0, '127.0.0.1', () => resolve({ server, port: server.address().port })));
}

// --- one sample -------------------------------------------------------------------
const { chromium } = await import('playwright');
async function sample(port, requests) {
  const browser = await chromium.launch({ channel: 'chrome', headless: true, args: ['--no-sandbox'] });
  try {
    const page = await browser.newPage();
    await page.goto(`http://127.0.0.1:${port}/bench.html`);
    return await page.evaluate(async (requests) => {
      const t0 = performance.now();
      const w = new Worker('./worker.js');
      const ask = (msg, type) => new Promise((resolve, reject) => {
        w.onerror = (e) => reject(new Error(e.message || 'worker error'));
        w.onmessage = (ev) => { if (ev.data.type === type) resolve(ev.data); };
        w.postMessage(msg);
      });
      const call = async (id, verb, params) =>
        (await ask({ type: 'request', request: { v: 1, id, verb, params } }, 'response')).envelope;
      await call('ready', 'capabilities', {});
      const readyMs = performance.now() - t0;
      const envelopes = [];
      const t1 = performance.now();
      for (const [i, r] of requests.entries()) envelopes.push(await call(`w-${i}`, r.verb, r.params));
      const ms = performance.now() - t1;
      w.terminate();
      return { readyMs, ms, envelopes };
    }, requests);
  } finally {
    await browser.close();
  }
}

// --- run --------------------------------------------------------------------------
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};
const r1 = (x) => Math.round(x * 10) / 10;
// Key order can differ between builds (it follows atom handles), so compare
// results with object keys sorted.
const canon = (v) => Array.isArray(v) ? v.map(canon)
  : v && typeof v === 'object' ? Object.fromEntries(Object.keys(v).sort().map((k) => [k, canon(v[k])])) : v;

const servers = [];
const runs = dirs.map(() => Object.fromEntries(names.map((n) => [n, []])));
const hashes = {};
let error = null;
try {
  for (const d of dirs) servers.push(await serve(d));
  for (const n of names) {
    for (let i = 0; i < samples; i++) {
      const order = dirs.map((_, k) => k);
      if (i % 2) order.reverse();
      for (const k of order) {
        await waitForQuiet();
        refuseBattery();
        const s = await sample(servers[k].port, WORKLOADS[n]);
        const bad = s.envelopes.find((e) => e.status !== 'success');
        if (bad) throw new Error(`${n} on ${dirs[k]}: ${JSON.stringify(bad).slice(0, 300)}`);
        const h = createHash('sha256').update(JSON.stringify(canon(s.envelopes.map((e) => e.result)))).digest('hex');
        hashes[n] ??= h;
        if (hashes[n] !== h) throw new Error(`${n}: ${dirs[k]} gave a different result from the first sample`);
        runs[k][n].push({ ms: s.ms, readyMs: s.readyMs });
        console.error(`${n} ${i + 1}/${samples} [${k}] ${r1(s.ms)}ms (ready ${r1(s.readyMs)}ms)`);
      }
    }
  }
} catch (e) {
  error = e;
} finally {
  for (const { server } of servers) server.close();
}
if (error) fail(error.message);

// --- report -----------------------------------------------------------------------
const report = {
  v: 1, recorded: new Date().toISOString(), samples, power,
  builds: dirs.map((dir, k) => ({
    dir,
    workloads: Object.fromEntries(names.map((n) => {
      const ms = runs[k][n].map((x) => x.ms);
      const delta = ms.map((x, i) => x - runs[0][n][i].ms);
      return [n, {
        median: r1(median(ms)), min: r1(Math.min(...ms)), max: r1(Math.max(...ms)),
        readyMedian: r1(median(runs[k][n].map((x) => x.readyMs))),
        ...(k ? { deltaMedian: r1(median(delta)), slowerIn: delta.filter((x) => x > 0).length } : {}),
      }];
    })),
  })),
};
if (json) console.log(JSON.stringify(report, null, 2));
else {
  console.log(`\nworkloads: median ms [min-max], n=${samples}, power: ${power.mains === null ? 'unknown' : power.mains ? 'mains' : 'BATTERY'}`);
  for (const [k, b] of report.builds.entries()) {
    console.log(`\n[${k}] ${b.dir}`);
    for (const [n, w] of Object.entries(b.workloads)) {
      const vs = k ? `   vs [0]: ${w.deltaMedian > 0 ? '+' : ''}${w.deltaMedian} ms, slower in ${w.slowerIn}/${samples}` : '';
      console.log(`  ${n.padEnd(18)} ${String(w.median).padStart(8)} [${w.min}-${w.max}]${vs}`);
    }
  }
}
