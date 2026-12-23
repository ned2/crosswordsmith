#!/usr/bin/env node
// state-replay.mjs - boot two saved states through the SHIPPED swipl-web.js
// and .wasm, under node but as the worker does (state preset in wasm memory,
// one forEach engine per request), replay the same requests on both and
// require identical answers. make-state.sh runs it on the untrimmed and the
// trimmed state of one save, so any difference is the trim's doing.
//
//   node state-replay.mjs WEB_DIR UNTRIMMED TRIMMED STATE_DROP
//
// The requests cover every verb, every lint profile and export form, each
// kind of error answer, malformed JSON and stack exhaustion. Answers alone
// are not enough: a caller such as catch(G, _, fail) turns the existence
// error of a missing predicate into an ordinary failure. So a user:exception/3
// hook (SWI's hook for undefined predicates, called before any catch/3 sees
// the error) records every undefined call, and the two records must match
// too. The hook is itself checked: a dropped predicate called inside
// catch(_, _, fail) has to show up in the record.

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';

const [webDir, fullPath, trimPath, dropPath] = process.argv.slice(2);
if (!dropPath) { console.error('usage: state-replay.mjs WEB_DIR UNTRIMMED TRIMMED STATE_DROP'); process.exit(2); }
const REPO = path.resolve(import.meta.dirname, '../..');
const text = (f) => readFileSync(path.join(REPO, f), 'utf8');
const json = (f) => JSON.parse(text(f));

// --- requests: [name, verb, params, stack limit], or a raw payload string -----
const clues = (ws) => ws.map((answer) => ({ answer }));
const fixtureWords = (f) => [...text(`fixtures/${f}.pl`).replace(/%.*$/gm, '').matchAll(/\[\s*'([^']+)'\s*[,\]]/g)].map((m) => m[1]);
const TOY = clues(['CAT', 'CAR', 'ARC', 'RAT', 'TAR']);
const HEAVY = clues(fixtureWords('ladder_15x15_36w'));
const grid = json('fixtures/fill_grid_3.json');
const dictionary = text('fixtures/wordlist_sample.txt');
const layouts = { placed: json('tests/golden/arrange_bundled_17_fixed.json'), styled: json('fixtures/styled_layout.json'),
                  titled: json('fixtures/titled_layout.json'), bad: json('fixtures/lint_fail_layout.json'), junk: { a: 1 }, array: [1] };
const requests = [
  ['capabilities', 'capabilities', {}],
  ['bundled 17', 'arrange', { clues: clues(fixtureWords('bundled_17_clues')), size: 17 }],
  ['seeded', 'arrange', { clues: TOY, size: 9, seed: 42 }],
  ['max', 'arrange', { clues: TOY, size: 9, mode: 'max' }],
  ['best effort', 'arrange', { clues: [...TOY, { answer: 'ZZZ' }], size: 5, bestEffort: true }],
  ['unicode + meta', 'arrange', { clues: [{ answer: 'éCLAIR', meta: { clue: '"é" – 🐈\u2028\\', n: 1.5, x: null, l: [1, 'a', true, {}] } },
                                          { answer: 'ÉCLAT' }, { answer: 'NEW YORK' }, { answer: 'МОСКВА' }, { answer: '日本' }], size: 15, bestEffort: true }],
  ['unplaceable', 'arrange', { clues: clues(['AAAA', 'BBBB', 'CCCC']), size: 4 }],
  ['grid too small', 'arrange', { clues: clues(['ELEPHANT']), size: 4, bestEffort: true }],
  ['stack exhaustion', 'arrange', { clues: HEAVY, size: 15 }, 300000],
  ['after exhaustion', 'arrange', { clues: TOY, size: 5 }],
  ['bad stack limit', 'arrange', { clues: TOY, size: 5 }, 20000],
  ...Object.entries({
    'no params': undefined, 'params string': 'x', 'no clues': {}, 'clues string': { clues: 'a' }, 'clue number': { clues: [1] },
    'answer number': { clues: [{ answer: 5 }] }, 'empty answer': { clues: [{ answer: '' }] }, 'meta string': { clues: [{ answer: 'CAT', meta: 'x' }] },
    duplicate: { clues: clues(['CAT', 'CAT']) }, 'bad size': { clues: TOY, size: 'x' }, 'size over cap': { clues: TOY, size: 1000 },
    'bad mode': { clues: TOY, mode: 'zz' }, 'bad seed': { clues: TOY, seed: -1 }, 'bad bestEffort': { clues: TOY, bestEffort: 'yes' },
    'seed + bestEffort': { clues: TOY, seed: 1, bestEffort: true },
  }).map(([n, p]) => [n, 'arrange', p]),
  ...Object.entries(layouts).flatMap(([n, layout]) => [
    ...['toc', 'blocked-uk', 'american', 'barred-ximenean'].flatMap((profile) => [true, false].map((allowAsymmetry) =>
      [`lint ${n} ${profile} ${allowAsymmetry}`, 'lint', { layout, profile, allowAsymmetry }])),
    ...['ipuz', 'exolve'].map((to) => [`export ${n} ${to}`, 'export', { layout, to }]),
  ]),
  ['lint no layout', 'lint', {}], ['lint no profile', 'lint', { layout: layouts.styled }],
  ['lint bad profile', 'lint', { layout: layouts.styled, profile: 'x' }],
  ['lint bad asymmetry', 'lint', { layout: layouts.styled, profile: 'toc', allowAsymmetry: 'no' }],
  ['lint broken words', 'lint', { layout: { ...layouts.styled, words: [{ direction: 'up' }] }, profile: 'toc' }],
  ['export no form', 'export', { layout: layouts.styled }], ['export bad form', 'export', { layout: layouts.styled, to: 'pdf' }],
  ['fill', 'fill', { grid, dictionary }],
  ['fill rng seed', 'fill', { grid, dictionary, seed: 7 }],
  ['fill seeded', 'fill', { grid, dictionary, seeds: json('fixtures/fill_seed_3.json') }],
  ['fill fragment', 'fill', { grid, dictionary: text('fixtures/dict_cow_pig.txt'), seeds: json('fixtures/fill_seed_cow_top_thin.json') }],
  ['fill seed clash', 'fill', { grid, dictionary, seeds: json('fixtures/fill_seed_cow_off_thin.json') }],
  ['fill scored', 'fill', { grid, dictionary: text('fixtures/dict_scored_sample.txt'), minScore: 50 }],
  ['fill 5x5', 'fill', { grid: json('fixtures/fill_grid_05a.json'), dictionary: text('fixtures/dict/enable_10k.txt'), seed: 3 }],
  ['fill budget', 'fill', { grid: json('fixtures/fill_grid_13a.json'), dictionary: text('fixtures/dict/enable_10k.txt'), budget: 20000 }],
  ['fill no fill', 'fill', { grid, dictionary: 'ABC\nDEF\n' }],
  ['fill odd dictionary', 'fill', { grid, dictionary: 'a;b;c\n;;\n12\né\nCAT;x\n' }],
  ...Object.entries({
    'no grid': {}, 'grid string': { grid: 'x', dictionary }, 'bad mask': { grid: { name: 'a', size: 3, mask: ['..', '#'] }, dictionary },
    'no dictionary': { grid }, 'dictionary number': { grid, dictionary: 5 }, 'bad minScore': { grid, dictionary, minScore: 'x' },
    'bad budget': { grid, dictionary, budget: -1 }, 'bad seeds': { grid, dictionary, seeds: { a: 1 } }, 'seeds array': { grid, dictionary, seeds: [1] },
  }).map(([n, p]) => ['fill ' + n, 'fill', p]),
  ['unknown verb', 'nope', {}], ['empty verb', '', {}],
  ['truncated JSON', 'arrange', '{"v":1,"id":"x","params":{"clues":['], ['not an object', 'arrange', '[1]'], ['empty payload', 'arrange', ''],
  ['duplicate key', 'arrange', '{"v":1,"v":1}'], ['version', 'arrange', '{"v":9,"id":"x"}'], ['odd id', 'capabilities', '{"v":1,"id":{"a":1}}'],
];

// --- one engine ---------------------------------------------------------------
const wasm = new WebAssembly.Module(readFileSync(path.join(webDir, 'swipl-web.wasm')));
let output = [];                // anything the engine prints
const { log: say, error: report } = console;
console.log = console.error = (...a) => output.push(a.join(' '));    // prolog.js uses both
const SWIPL = createRequire(import.meta.url)(path.resolve(webDir, 'swipl-web.js'));

async function run(statePath) {
  const state = readFileSync(statePath);
  output = [];
  let memory;
  const module = await SWIPL({
    arguments: [],
    locateFile: (f) => path.join(webDir, f),
    print: (s) => output.push(s), printErr: (s) => output.push(s),
    instantiateWasm: (imports, receive) => {
      WebAssembly.instantiate(wasm, imports).then((instance) => {
        memory = Object.values(instance.exports).find((x) => x instanceof WebAssembly.Memory);
        receive(instance, wasm);
      });
      return {};
    },
    preRun: [(M) => {
      const initialise = M._PL_initialise;
      M._PL_initialise = function (...args) {
        const ptr = M._malloc(state.length);
        new Uint8Array(memory.buffer, ptr, state.length).set(state);
        if (!M._PL_set_resource_db_mem(ptr, state.length)) throw new Error(`${statePath} is not a valid saved state`);
        return initialise.apply(this, args);
      };
    }],
  });
  const P = module.prolog;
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
  for (const [name, verb, params, limit] of requests) {
    const payload = typeof params === 'string' && !/string/.test(name) ? params : JSON.stringify({ v: 1, id: 'x', verb, params });
    let answer = null;
    try {
      await P.forEach('set_prolog_flag(stack_limit, Limit), browser_dispatch(Verb, Payload, Json)',
        { Verb: verb, Payload: payload, Limit: limit ?? 256000000 },
        (b) => { answer ??= b.Json; }, { engine: true, heartbeat: 50000 });
    } catch (err) { answer = `threw: ${err?.message ?? err}`; }
    answers.push({ name, answer, undefined: undefinedCalls() });
  }
  return { answers, once, undefinedCalls, output: output.slice() };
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
