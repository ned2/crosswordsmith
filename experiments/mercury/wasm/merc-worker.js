import create from './out/web.mjs';
const ready = create().then(m => { m._init(); return m; });
self.onmessage = async ({ data }) => {
  const m = await ready;
  self.postMessage(m.ccall('solve', 'string', ['string', 'number', 'number'], [data.words, data.size, data.seed]));
};
