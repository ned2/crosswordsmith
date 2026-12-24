// heavy_words.mjs - word sets for the probes that need real search work, parsed
// from the native benchmark's fixtures at import time (not checked-in copies), so
// they cannot drift from what the ratchet and the parity check run on.
//
//   HEAVY   36 words, 15x15: a large layout, found in ~1.1M inferences.
//   DENSE   16 words, 17x17: the slowest rung that completes, ~4.7M inferences.
//   ENDLESS 16 words, 15x15: runs until the 500M budget is spent (tens of
//           seconds). For cancellation: it is still running whenever a probe
//           aborts it. If a better search ever places it, the probes that abort
//           it fail; pick another unproven list then (docs/experiments.md, A-F1).

import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const FIXTURES = join(dirname(fileURLToPath(import.meta.url)), '../../fixtures');

// Each fixture is a single clues/1 fact of bare-[Answer] entries: `['DFAD'],`.
// Fail loudly on format drift: a silently short list would be a toy search.
function fixtureWords(file, count) {
  const body = readFileSync(join(FIXTURES, file), 'utf8').match(/^clues\(\[([\s\S]*?)\]\)\./m);
  const words = body ? [...body[1].matchAll(/\['([A-Z]+)'\]/g)].map((m) => m[1]) : [];
  if (words.length !== count)
    throw new Error(`heavy_words: expected ${count} words from ${file}, got ${words.length} (fixture format changed?)`);
  return words;
}

export const HEAVY = fixtureWords('ladder_15x15_36w.pl', 36);
export const DENSE = fixtureWords('benchmark_16_dense_words.pl', 16);
export const ENDLESS = fixtureWords('toc_demo.pl', 16);
