// stack_free.mjs - a request's Prolog stacks are freed when it ends.
//
// Repeats a request that grows its stacks to tens of MB and trims them again,
// all on one engine under node (booted as the worker boots it), then requires
// WASM memory to have stopped growing after the second. It fails on an engine
// whose stacks are mmap()ed: Emscripten cannot unmap the trimmed-off tail, and
// then never frees the stack (wasm/build/web-alloc.c).
//
// Run: node wasm/test/stack_free.mjs [CLIENT_DIR]   (exit 0 = pass)
import { existsSync, readFileSync } from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { bootEngine, loadModule } from '../build/node-engine.mjs';

const client = path.resolve(process.argv[2] ?? path.join(path.dirname(fileURLToPath(import.meta.url)), '../client'));
const file = (name) => path.join(client, name);
const engine = await bootEngine({
  js: file('swipl-web.js'),
  wasm: loadModule(file('swipl-web.wasm')),
  deferred: existsSync(file('swipl-web.deferred.wasm')) ? loadModule(file('swipl-web.deferred.wasm')) : undefined,
  state: readFileSync(file('crosswordsmith.prc')),
  home: client,
});

const mb = () => Math.round(engine.memory.buffer.byteLength / 1e6);
const sizes = [];
for (let i = 0; i < 8; i++) {
  await engine.prolog.forEach(
    "( length(L, 1000000), L = [_|_], fail ; '$garbage_collect'(0), trim_stacks )", {},
    () => {}, { engine: true, heartbeat: 50000 });
  sizes.push(mb());
}
// The first request sets the peak; the second may fragment what it left.
const ok = sizes[0] >= 30 && sizes.at(-1) === sizes[1];
console.log(`  ${ok ? 'PASS' : 'FAIL'}  8 large requests on one engine: WASM memory ${sizes.join(', ')} MB`);
if (sizes[0] < 30) console.log('        (the request no longer needs large stacks: the test proves nothing)');
process.exit(ok ? 0 : 1);
