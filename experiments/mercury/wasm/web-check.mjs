// The browser build against native Mercury: the ned.sh request for 200 seeds.
//   node wasm/web-check.mjs > web.txt     (one answer per line)
const { default: create } = await import('./out/web.mjs');
const m = await create(); m._init();
for (let s = 0; s < 200; s++)
  console.log(s, m.ccall('solve', 'string', ['string', 'number', 'number'], ['ABOUT CREATIONS PUBLICATIONS BLOG CROSSWORD GITHUB', 13, s]));
