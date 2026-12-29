// gc_space.mjs - a garbage collection reserves the local stack it needs.
//
// Runs one small program under node with many sizes, each in a new Prolog
// engine. Unless SWI's pl-gc.c is patched (wasm/build/gc-space.patch), a few
// sizes in every 1553 leave just too little local stack: the collection then
// corrupts memory, and the engine traps or hangs. So the sizes run in a child
// process with a time limit.
//
// Run: node wasm/test/gc_space.mjs [CLIENT_DIR]   (exit 0 = pass)
import { existsSync, readFileSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { bootEngine, loadModule } from '../build/node-engine.mjs';

const FROM = 2000, TO = 4000;
const self = fileURLToPath(import.meta.url);
const client = path.resolve(process.argv[2] ?? path.join(path.dirname(self), '../client'));

if (process.argv[3] !== 'child') {
  const run = spawnSync(process.execPath, [self, client, 'child'], { encoding: 'utf8', timeout: 120000 });
  const last = run.stdout.trim().split('\n').at(-1);
  const ok = run.status === 0 && last === 'done';
  console.log(`  ${ok ? 'PASS' : 'FAIL'}  garbage collection at ${TO - FROM + 1} stack sizes`);
  if (!ok) {
    console.log(`        last size started: ${last || 'none'}; ${run.error?.code ?? `exit ${run.status}`}`);
    console.log(run.stderr.trim().split('\n').slice(-5).join('\n'));
  }
  process.exit(ok ? 0 : 1);
}

const file = (name) => path.join(client, name);
const engine = await bootEngine({
  js: file('swipl-web.js'),
  wasm: loadModule(file('swipl-web.wasm')),
  deferred: existsSync(file('swipl-web.deferred.wasm')) ? loadModule(file('swipl-web.deferred.wasm')) : undefined,
  state: readFileSync(file('crosswordsmith.prc')),
  home: client,
});
// Each query gets a new Prolog engine, whose stacks start small.
const query = async (goal, input = {}) => {
  let found = false;
  await engine.prolog.forEach(goal, input, () => { found = true; }, { engine: true });
  if (!found) throw new Error(`failed: ${goal}`);
};

// An old term with R pointers to younger ones, then work that starts a minor
// collection: that keeps one term reference per pointer on the local stack.
await query(`maplist(assertz, [
  ( gc_space(R) :- functor(Old, old, R), '$garbage_collect'(0), gc_space_fill(R, Old),
      gc_space_alloc(50000), arg(R, Old, X), X == f(R) ),
  ( gc_space_fill(I, T) :- ( I =:= 0 -> true ; arg(I, T, f(I)), I1 is I-1, gc_space_fill(I1, T) ) ),
  ( gc_space_alloc(N) :- ( N =:= 0 -> true ; atom_length(abc, L), _ = g(N, L, _), N1 is N-1, gc_space_alloc(N1) ) )
])`);
for (let size = FROM; size <= TO; size++) {
  console.log(size);
  await query('gc_space(R)', { R: size });
}
console.log('done');
process.exit(0);
