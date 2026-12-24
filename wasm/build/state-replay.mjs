#!/usr/bin/env node
// state-replay.mjs - boot two saved states on the browser engine, under node
// but as the worker does (node-engine.mjs), replay the same requests on both
// and require identical answers. make-state.sh runs it on the untrimmed and the
// trimmed state of one save, so any difference is the trim's doing.
//
//   node state-replay.mjs ENGINE_DIR UNTRIMMED TRIMMED STATE_DROP
//
// ENGINE_DIR holds the linked swipl-web.{js,wasm,data}, before split-wasm.py.
//
// The requests are REPLAY in engine-requests.mjs. Answers alone are not
// enough: a caller such as catch(G, _, fail) turns the existence error of a
// missing predicate into an ordinary failure. So a user:exception/3 hook
// (SWI's hook for undefined predicates, called before any catch/3 sees the
// error) records every undefined call, and the two records must match too. The
// hook is itself checked: a dropped predicate called inside catch(_, _, fail)
// has to show up in the record.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { REPLAY as requests } from './engine-requests.mjs';
import { bootEngine, loadModule } from './node-engine.mjs';

const [engineDir, fullPath, trimPath, dropPath] = process.argv.slice(2);
if (!dropPath) { console.error('usage: state-replay.mjs ENGINE_DIR UNTRIMMED TRIMMED STATE_DROP'); process.exit(2); }

// --- one engine ---------------------------------------------------------------
const wasm = loadModule(path.join(engineDir, 'swipl-web.wasm'));
let output = [];                // anything the engine prints
const { log: say, error: report } = console;
console.log = console.error = (...a) => output.push(a.join(' '));    // prolog.js uses both

async function run(statePath) {
  output = [];
  const engine = await bootEngine({ js: path.join(engineDir, 'swipl-web.js'), wasm, state: readFileSync(statePath), home: engineDir });
  const P = engine.prolog;
  const once = (goal, input = {}) => {
    const r = P.query(goal, input).once();
    if (!r || r.success === false || r.error) throw new Error(`${goal}: ${r?.message ?? 'failed'}`);
    return r;
  };
  once(`assertz((user:exception(undefined_predicate, PI, _) :-
                   term_to_atom(PI, A), assertz(user:replay_undefined(A)), fail)),
        dynamic(user:replay_undefined/1)`);
  const undefinedCalls = () => {
    const r = once('findall(A, retract(user:replay_undefined(A)), L0), sort(L0, L), atomic_list_concat(L, \'\\n\', Text)');
    return r.Text;
  };
  const answers = [];
  for (const request of requests) {
    const answer = await engine.ask(request);
    answers.push({ name: request.name, answer, undefined: undefinedCalls() });
  }
  return { answers, once, undefinedCalls, output: [...output, ...engine.output] };
}

const failures = [];
const boot = (p) => run(p).catch((err) => { report(`state-replay FAILED: ${p}: ${err?.message ?? err}\n  ${output.join('\n  ')}`); process.exit(1); });
const [full, trim] = [await boot(fullPath), await boot(trimPath)];
full.answers.forEach((f, i) => {
  const t = trim.answers[i];
  if (f.answer !== t.answer) failures.push(`${f.name}: answer differs\n    untrimmed ${String(f.answer).slice(0, 300)}\n    trimmed   ${String(t.answer).slice(0, 300)}`);
  if (f.undefined !== t.undefined) failures.push(`${f.name}: undefined calls differ\n    untrimmed ${f.undefined.replaceAll('\n', ' ')}\n    trimmed   ${t.undefined.replaceAll('\n', ' ')}`);
});
if (full.output.join('\n') !== trim.output.join('\n')) failures.push(`console output differs\n    untrimmed ${full.output.join(' | ').slice(0, 500)}\n    trimmed   ${trim.output.join(' | ').slice(0, 500)}`);

// The replay must have reached what it names, on the untrimmed state too.
const kinds = new Set(full.answers.map(({ answer }) => {
  if (!answer?.startsWith('{')) return answer;
  const e = JSON.parse(answer);
  return e.status === 'error' ? `error:${e.error.type}` : e.status;
}));
for (const k of ['success', 'failure', 'error:validation', 'error:unknown_verb', 'error:unsupported_version', 'error:budget_exceeded', 'error:resource_exhausted'])
  if (!kinds.has(k)) failures.push(`the replay no longer produces a "${k}" answer`);
if (full.answers.some(({ answer }) => answer === null)) failures.push('a request got no answer');

// The undefined-call record must see a dropped predicate behind catch/3.
const first = readFileSync(dropPath, 'utf8').split('\n').find((l) => /^\w+:\w+\/\d+\.$/.test(l));
if (first) {
  const [, m, n, a] = first.match(/^(\w+):(\w+)\/(\d+)\.$/);
  trim.once(`functor(G, ${n}, ${a}), ( catch(${m}:G, _, fail) -> true ; true )`);
  if (!trim.undefinedCalls().includes(`${n}/${a}`)) failures.push(`calling dropped ${m}:${n}/${a} was not recorded`);
} else failures.push('no plain entry in the drop list to test the undefined-call record with');

if (failures.length) {
  report(`state-replay FAILED:\n  ${failures.join('\n  ')}`);
  process.exit(1);
}
say(`  state replay: ${requests.length} requests answered identically by the untrimmed and trimmed states`);
process.exit(0);
