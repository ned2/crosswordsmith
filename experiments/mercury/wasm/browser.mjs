// The ned.sh request in headless Chrome, both engines, each in its own worker:
// time from `new Worker` to the first answer, then for later answers.
//   node wasm/browser.mjs PATH-TO-SHIPPED/wasm [ROUNDS]
import http from 'node:http';
import { createRequire } from 'node:module';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
const shipped = path.resolve(process.argv[2]), rounds = +(process.argv[3] ?? 15), here = import.meta.dirname;
const { chromium } = createRequire(path.join(shipped, 'test/'))('playwright');
const types = { '.js': 'text/javascript', '.mjs': 'text/javascript', '.wasm': 'application/wasm', '.html': 'text/html' };
const server = http.createServer(async (req, res) => {
  const p = new URL(req.url, 'http://x').pathname;
  if (p === '/') { res.setHeader('content-type', 'text/html'); res.end('<!doctype html>'); return; }
  const file = p.startsWith('/swi/') ? path.join(shipped, p.slice(5)) : path.join(here, p.slice(6));
  try { const b = await readFile(file);
    res.writeHead(200, { 'content-type': types[path.extname(file)] ?? 'application/octet-stream', 'cache-control': 'max-age=3600' }); res.end(b);
  } catch { res.writeHead(404); res.end(); }
}).listen(0, '127.0.0.1');
await new Promise(r => server.once('listening', r));
const browser = await chromium.launch({ channel: 'chrome', headless: true, args: ['--no-sandbox'] });
const page = await (await browser.newContext()).newPage();
page.on('pageerror', e => console.error('pageerror', e.message));
await page.goto(`http://127.0.0.1:${server.address().port}/`);
const words = 'ABOUT CREATIONS PUBLICATIONS BLOG CROSSWORD GITHUB'.split(' ');
const run = kind => page.evaluate(async ({ kind, words }) => {
  const t0 = performance.now();
  const w = kind === 'swi' ? new Worker('/swi/client/worker.js') : new Worker('/merc/merc-worker.js', { type: 'module' });
  const ask = seed => new Promise((ok, bad) => {
    w.onerror = e => bad(new Error(e.message));
    w.onmessage = ({ data }) => { if (kind !== 'swi') ok(data); else if (data.type === 'response') ok(JSON.stringify(data.envelope)); };
    w.postMessage(kind === 'swi'
      ? { type: 'request', request: { v: 1, id: String(seed), verb: 'arrange', params: { clues: words.map(answer => ({ answer })), size: 13, mode: 'fixed', seed } } }
      : { words: words.join(' '), size: 13, seed });
  });
  const answer = await ask(1), first = performance.now() - t0, later = [];
  for (let s = 2; s <= 11; s++) { const t = performance.now(); await ask(s); later.push(performance.now() - t); }
  w.terminate();
  return { answer, first, later: later.sort((a, b) => a - b)[5] };
}, { kind, words });
const med = a => a.sort((x, y) => x - y)[a.length >> 1];
const got = { swi: [], merc: [] };
for (let i = 0; i <= rounds; i++) for (const k of ['swi', 'merc']) {
  const r = await run(k);
  if (i === 0) console.log(k, 'first ever', r.first.toFixed(1), 'ms', r.answer.slice(0, 160)); else got[k].push(r);
}
for (const k of ['swi', 'merc']) console.log(`${k.padEnd(5)} new worker to first answer ${med(got[k].map(r => r.first)).toFixed(1)} ms; later answers ${med(got[k].map(r => r.later)).toFixed(2)} ms`);
await browser.close(); server.close();
