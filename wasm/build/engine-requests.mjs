// engine-requests.mjs - the fixed requests the build's checks run on the browser
// engine under node (node-engine.mjs).
//
//   REPLAY   what state-replay.mjs compares the trimmed and untrimmed states on:
//            every verb, every lint profile and export form, each kind of error
//            answer, malformed JSON and stack exhaustion
//   PROFILE  REPLAY plus wider ordinary use: other sizes, seeds, scripts,
//            numbers, dictionaries, stack limits and mistakes. split-wasm.py
//            keeps every C function these run in the file that starts the
//            engine. Generic inputs only, never tuned to one consumer
//            (wasm/README.md, "Design rule: no single consumer")
//
// A request is { name, verb, params, limit, raw, slow }: limit = stack limit in
// bytes, raw = a payload string sent as it is, slow = takes more than about a
// second, so only the profile runs it.

import { readFileSync } from 'node:fs';
import path from 'node:path';

const REPO = path.resolve(import.meta.dirname, '../..');
const text = (f) => readFileSync(path.join(REPO, f), 'utf8');
const json = (f) => JSON.parse(text(f));

// [name, verb, params, stack limit], or a raw payload string for params
const clues = (ws) => ws.map((answer) => ({ answer }));
const fixtureWords = (f) => [...text(`fixtures/${f}.pl`).replace(/%.*$/gm, '').matchAll(/\[\s*'([^']+)'\s*[,\]]/g)].map((m) => m[1]);
const TOY = clues(['CAT', 'CAR', 'ARC', 'RAT', 'TAR']);
const HEAVY = clues(fixtureWords('ladder_15x15_36w'));
const grid = json('fixtures/fill_grid_3.json');
const dictionary = text('fixtures/wordlist_sample.txt');
const layouts = { placed: json('tests/golden/arrange_bundled_17_fixed.json'), styled: json('fixtures/styled_layout.json'),
                  titled: json('fixtures/titled_layout.json'), bad: json('fixtures/lint_fail_layout.json'), junk: { a: 1 }, array: [1] };
const replay = [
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
export const REPLAY = replay.map(([name, verb, params, limit]) =>
  typeof params === 'string' && !/string/.test(name) ? { name, verb, raw: params, limit } : { name, verb, params, limit });

// --- the wider profile ---------------------------------------------------------
const extra = [];
const add = (verb) => (name, params, more = {}) => extra.push({ name: `${verb} ${name}`, verb, params, ...more });
const [arrange, lint, exportAs, fill] = ['arrange', 'lint', 'export', 'fill'].map(add);
const words = (f, size) => ({ clues: clues(fixtureWords(f)), size });
const metas = [{ clue: 'Clue "é" – 1\\', n: -3, f: 1.5, x: null, l: [1, 'a', true, {}] }, { clue: '🐈\t\u2028', deep: { a: [[], -0.0, 1e300, 5e-324, 0.1] } },
               { big: 12345678901234567890, neg: -98765432109876543210, t: false, s: '' }];
const withMeta = (list) => list.map((c, i) => ({ ...c, meta: metas[i % metas.length] }));

// arrange: sizes, seeds, modes, scripts
for (const seed of [0, 1, 3, 99, 31337, 987654321, 1e9]) arrange(`toy seed ${seed}`, { clues: TOY, size: 9, seed });
arrange('toy meta', { clues: withMeta(TOY), size: 9, mode: 'max', seed: 4 });
arrange('toy default size', { clues: TOY });
for (const [f, size] of [['benchmark_08_words', 15], ['benchmark_70_mesh_words', 21], ['ladder_09x09_16w', 9], ['ladder_09x09_17w', 9], ['ladder_15x15_12w', 15],
                         ['ladder_15x15_28w', 17], ['ladder_15x15_40w', 15], ['ladder_21x21_25w', 21], ['ladder_21x21_80w', 21], ['ladder_21x21_82w', 21],
                         ['quality_22_mesh', 13], ['quality_61_mesh', 21], ['real_13x13_12w', 13], ['real_15x15_18w', 17], ['toc_demo', 21]]) {
  arrange(f, words(f, size));
  arrange(`${f} best`, { ...words(f, size - 2), clues: withMeta(words(f).clues), bestEffort: true });
  arrange(`${f} max`, { ...words(f, 23), mode: 'max' });
  arrange(`${f} seed max`, { ...words(f, 21), seed: 7, mode: 'max' });
}
for (let i = 0; i < 25; i++) arrange(`repeat ${i}`, { ...words('ladder_15x15_12w', 17), seed: 100 + i });
for (const [name, list] of Object.entries({
  cyrillic: ['МОСКВА', 'КВАС', 'АВТОР', 'москва'], greek: ['ΑΘΗΝΑ', 'ΝΑΟΣ', 'ναός'], turkish: ['IŞIK', 'ışık', 'İZMİR'], german: ['STRASSE', 'straße', 'ÄRGER'],
  polish: ['ŁÓDŹ', 'łódź', 'ŻÓŁW'], arabic: ['كتاب', 'باب'], hebrew: ['שלום', 'לום'], cjk: ['日本', '本日'], hangul: ['한국', '국한'], combining: ['CAFE\u0301', 'e\u0301TE'],
  astral: ['𝐀𝐁', '🐈A'], phrases: ["O'BRIEN", 'ICE-CREAM', 'NEW YORK', 'naïve'], digits: ['B2B', '2000'], punctuation: ['A.B', 'A/B', 'A&B'], blanks: [' ', '\t', 'A B'],
})) for (const bestEffort of [false, true]) arrange(`${name} ${bestEffort}`, { clues: withMeta(clues(list)), size: 11, bestEffort });
// crowded lists, for the search with large integers (layout_proof.pl): one it places, one it soon rules out, and two that need it without a limit
for (const [size, ...list] of [[8, 'ADOWN', 'VESICAL', 'SOLENOID', 'SHOOKS', 'CALLABLE', 'RESULTS'], [4, 'CD', 'CDE', 'DBB', 'BDF'],
                               [10, 'BIOPSIC', 'WINESHOP', 'ALERTING', 'ROVINGLY', 'FLUSTERED', 'ESTRINS', 'DIPPERS', 'BURIAL'],
                               [12, 'BLABBY', 'TIMEWORN', 'KNELLS', 'SECEDERS', 'KYAR', 'LEGAL', 'PENTSTEMON', 'COCKSURELY', 'TINAMOUS', 'PREORDAINS', 'PARTY', 'TENSE']])
  arrange(`crowded ${list[0]}`, { clues: clues(list), size });
arrange('one letter', { clues: clues(['A']), size: 1 });
arrange('long', { clues: clues(['A'.repeat(40), 'AB']), size: 41 });
for (const limit of [131072, 150000, 200000, 250000, 500000]) arrange(`heavy cap ${limit}`, { clues: HEAVY, size: 15 }, { limit });
arrange('toy tiny cap', { clues: TOY, size: 5 }, { limit: 131072 });
for (const [name, params] of Object.entries({
  array: [], 'size array': { clues: TOY, size: [] }, 'size 0': { clues: TOY, size: 0 }, 'size float': { clues: TOY, size: 5.5 }, 'size huge': { clues: TOY, size: 1e6 },
  'size bignum': { clues: TOY, size: 1e30 }, 'seed float': { clues: TOY, seed: 1.5 }, 'seed big': { clues: TOY, size: 5, seed: 2 ** 60 }, 'seed bignum': { clues: TOY, size: 5, seed: 1e25 },
  'answer missing': { clues: [{ a: 1 }] }, 'answer null': { clues: [{ answer: null }] }, 'answer float': { clues: [{ answer: 12.5 }], size: 5 },
  'answer bignum': { clues: [{ answer: 123456789012345678901234567890 }], size: 5 }, 'answer object': { clues: [{ answer: { a: 1 } }] }, 'no list': { clues: [] },
  'meta null': { clues: [{ answer: 'CAT', meta: null }], size: 5 },
})) arrange(`bad ${name}`, params);
extra.push({ name: 'lone surrogate', verb: 'arrange', raw: '{"v":1,"id":"x","params":{"clues":[{"answer":"CAT","meta":{"a":"\\ud83d"}}],"size":5}}' });
for (const [name, raw] of Object.entries({ 'bad escape': '{"v":1,"id":"\\q"}', 'bad number': '{"v":1.}', 'big numbers': '{"v":1,"id":[1e400,1e-400,123456789012345678901234567890,-0.1e5]}',
  trailing: '{"v":1} x', 'bad token': '{"v":nul}', 'control character': '{"v":1,"id":"a\nb"}', spaces: ' \n\t{ "v" : 1 , "id" : "x" , "params" : { } } ' }))
  extra.push({ name: `JSON ${name}`, verb: 'capabilities', raw });

// lint and export: other layouts and mistakes
const { placed, styled, titled } = layouts;
for (const [name, layout] of Object.entries({ null: null, 'words string': { ...styled, words: 'x' }, 'no words': { ...styled, words: [] }, 'negative size': { ...titled, gridLength: -3 },
  'float size': { ...placed, gridLength: 7.5 }, 'size too small': { ...placed, gridLength: 3 }, 'words twice': { ...placed, words: [...placed.words, ...placed.words] },
  'half the words': { ...placed, words: placed.words.slice(0, placed.words.length >> 1) } })) {
  for (const profile of ['toc', 'blocked-uk', 'american', 'barred-ximenean']) lint(`${name} ${profile}`, { layout, profile });
  for (const to of ['ipuz', 'exolve']) exportAs(`${name} ${to}`, { layout, to });
}
exportAs('form number', { layout: styled, to: 3 });
exportAs('nothing', {});

// fill: grids, dictionaries, limits
const dict = (n) => text(`fixtures/dict/enable_${n}.txt`), stock = (n) => json(`fixtures/fill_grid_${n}.json`);
const scored = text('fixtures/dict_scored_sample.txt'), slow = { slow: true };
fill('seed 1', { grid, dictionary, seed: 1 });
fill('scored, no floor', { grid, dictionary: scored });
fill('split grid', { grid: stock('split3'), dictionary });
fill('4x4', { grid: stock('04a'), dictionary: dict('25k') });
fill('5x5 scored CRLF', { grid: stock('05a'), dictionary: dict('25k').split('\n').filter(Boolean).map((w, i) => `${w};${i % 100}`).join('\r\n'), minScore: 20, seed: 9 }, slow);
fill('9x9', { grid: stock('09a'), dictionary: dict('50k'), seed: 5 }, slow);
fill('11x11 seeded', { grid: stock('11a'), dictionary: dict('50k'), seeds: json('fixtures/fill_seed_11a.json') }, slow);
fill('13x13', { grid: stock('13a'), dictionary: dict('50k') }, slow);
fill('13x13 seed', { grid: stock('13a'), dictionary: dict('50k'), seed: 11 }, slow);
fill('15x15', { grid: stock('15a'), dictionary: dict('50k') }, slow);
fill('17x17', { grid: stock('17a'), dictionary: dict('50k') }, slow);
fill('budget in search', { grid: stock('13a'), dictionary: dict('10k'), budget: 200000 });
fill('budget in load', { grid: stock('15a'), dictionary: dict('25k'), budget: 5000 });
for (const limit of [1000000, 2000000, 8000000]) fill(`cap ${limit}`, { grid: stock('13a'), dictionary: dict('50k') }, { limit, slow: true });
for (const [name, d] of Object.entries({ lower: dictionary.toLowerCase(), empty: '', crlf: dictionary.replaceAll('\n', '\r\n'), bom: '\ufeff' + dictionary, 'scores float': 'CAT;1.5\nCOW;-2\nPIG;99999999999999999999\n',
  accents: 'ÉTÉ\nété\nКОТ\nкот\nCAT;5\n', nul: 'a;b;c\n;;\n12\n\u0000é\nCAT;x\n', tabs: 'CAT\t5\n COW \n' })) fill(`dictionary ${name}`, { grid, dictionary: d });
for (const [name, params] of Object.entries({ 'grid size': { grid: { size: 'x' }, dictionary }, 'mask too big': { grid: { name: 'z', size: 500, mask: ['.'] }, dictionary: 'CAT' },
  'seed both': { grid, dictionary, seeds: json('fixtures/fill_seed_cow_both.json') }, 'minScore float': { grid, dictionary: scored, minScore: 1.5 }, 'budget huge': { grid, dictionary, budget: 1e30 } })) fill(name, params);

export const PROFILE = [...REPLAY, ...extra];
if (new Set(PROFILE.map((r) => r.name)).size !== PROFILE.length) throw new Error('engine-requests.mjs: request names must differ');
