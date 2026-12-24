#!/usr/bin/env node
// split-profile.mjs - the two engine runs behind split-wasm.py.
//
//   node split-profile.mjs record ENGINE_JS INSTRUMENTED_WASM STATE HOME BYTES
//     Runs PROFILE (engine-requests.mjs) on a wasm in which every function sets
//     its own bit in the BYTES bytes from address 8 (split-wasm.py), and prints
//     the union as hex. Which functions run depends on what ran before, so each
//     request goes first on a fresh engine, and shuffles run them in turn on one
//     engine. It also depends on time (SWI acts on a garbage collection that
//     took long), so half the shuffles run on a clock that jumps, with frequent
//     atom garbage collection. Takes a few minutes.
//
//   node split-profile.mjs check ENGINE_JS WHOLE_WASM FIRST DEFERRED STATE HOME PLACEHOLDERS
//     Runs PROFILE, less the slow requests, on the whole and on the split
//     engine. Answers must be identical, and the split one must never call into
//     the deferred file: that would mean the up-front list is out of date.
//     PLACEHOLDERS is wasm-split's map from table slots to function names.
//
// The engine's clocks are replaced in both, so that runs are repeatable.

import { readFileSync } from 'node:fs';
import { PROFILE } from './engine-requests.mjs';
import { bootEngine, loadModule } from './node-engine.mjs';

const [mode, js, ...rest] = process.argv.slice(2);
const say = console.log;
console.log = console.warn = console.error = () => {};      // prolog.js is chatty
const fail = (m) => { process.stderr.write(`split-profile FAILED: ${m}\n`); process.exit(1); };
const random = (() => { let x = 7; return () => (x = (x * 1103515245 + 12345) % 2147483648) / 2147483648; })();
let now = 1.7e12, step = () => 0.005;                       // ms per reading
performance.now = () => (now += step()) - 1.7e12;
Date.now = () => Math.floor(now += step());
const quick = PROFILE.filter((r) => !r.slow);

if (mode === 'record') {
  const [wasmPath, statePath, home, size] = rest;
  const wasm = loadModule(wasmPath), state = readFileSync(statePath), union = new Uint8Array(Number(size));
  const boot = () => bootEngine({ js, wasm, state, home });
  const collect = (engine) => new Uint8Array(engine.memory.buffer, 8, union.length).forEach((x, i) => { union[i] |= x; });
  for (const request of PROFILE) {
    const engine = await boot();
    if (await engine.ask(request) === null) fail(`${request.name}: no answer`);
    collect(engine);
    globalThis.gc?.();
  }
  for (let n = 0; n < 6; n++) {
    const order = [...quick];
    for (let i = order.length - 1; i > 0; i--) { const j = Math.floor(random() * (i + 1)); [order[i], order[j]] = [order[j], order[i]]; }
    if (n === 3) step = () => random() * 50;
    const engine = await boot();
    if (n >= 3) engine.prolog.query('set_prolog_flag(agc_margin, 500)').once();
    for (const request of order) await engine.ask(request);
    collect(engine);
  }
  say(Buffer.from(union).toString('hex'));
} else if (mode === 'check') {
  const [whole, first, deferred, statePath, home, placeholders] = rest;
  const names = new Map(readFileSync(placeholders, 'utf8').split('\n').map((l) => l.split(':')));
  const called = (slots) => [...new Set(slots)].slice(0, 5).map((s) => names.get(String(s)) ?? `slot ${s}`).join(', ');
  const state = readFileSync(statePath), wrong = [];
  const a = await bootEngine({ js, wasm: loadModule(whole), state, home });
  const b = await bootEngine({ js, wasm: loadModule(first), deferred: loadModule(deferred), state, home });
  if (b.deferredCalls.length) wrong.push(`start-up called deferred functions (${called(b.deferredCalls)})`);
  for (const request of quick) {
    const before = b.deferredCalls.length;
    const [want, got] = [await a.ask(request), await b.ask(request)];
    if (want !== got) wrong.push(`${request.name}: answers differ\n    whole ${String(want).slice(0, 300)}\n    split ${String(got).slice(0, 300)}`);
    if (b.deferredCalls.length > before) wrong.push(`${request.name}: called deferred functions (${called(b.deferredCalls.slice(before))})`);
  }
  if (wrong.length) fail(`${wrong.length} problem(s)\n  ${wrong.slice(0, 10).join('\n  ')}`);
  say(`  split check: ${quick.length} requests answered identically, none needed the deferred file`);
} else fail('usage: see the header');
process.exit(0);
