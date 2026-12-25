// Start-up and one ned.sh request in a fresh process: node wasm/web-test.mjs
const t0 = performance.now();
const { default: create } = await import('./out/web.mjs');
const m = await create(); m._init();
const t1 = performance.now();
const words = 'ABOUT CREATIONS PUBLICATIONS BLOG CROSSWORD GITHUB';
const solve = seed => m.ccall('solve', 'string', ['string', 'number', 'number'], [words, 13, seed]);
const first = solve(1), t2 = performance.now();
let n = 0; for (let s = 2; s < 1002; s++) n += solve(s).startsWith('placed');
const t3 = performance.now(); m._bytes_used(); solve(1); const used = m._bytes_used();
console.log(`${first}\nstart-up ${(t1 - t0).toFixed(1)} ms, first request ${(t2 - t1).toFixed(2)} ms, ` +
  `then ${((t3 - t2) / 1000).toFixed(3)} ms each (${n}/1000 placed), ${(used / 1024).toFixed(0)} KiB per request, ` +
  `memory ${(m.HEAPU8?.length ?? 0) / 1048576} MiB`);
