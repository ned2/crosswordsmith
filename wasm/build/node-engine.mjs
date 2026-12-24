// node-engine.mjs - boot the browser engine under node the way the worker does:
// swipl-web.js, the saved state preset in wasm memory, one forEach engine per
// request. Used by the build's own checks (state-replay.mjs, split-profile.mjs).

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';

// js: swipl-web.js; wasm, deferred: WebAssembly.Module (deferred only for a
// split engine, see split-wasm.py); state: the .prc's bytes; home: directory
// of swipl-web.data. Returns
//   ask(request) -> the answer's JSON text, null for none, "threw: ..."
//   memory, prolog, output (lines the engine printed), and deferredCalls (the
//   table slot of each placeholder that was called).
export async function bootEngine({ js, wasm, deferred, state, home }) {
  const SWIPL = createRequire(import.meta.url)(path.resolve(js));
  const engine = { output: [], deferredCalls: [], memory: null, prolog: null };
  const print = (s) => engine.output.push(s);
  let exports = null, linked = false;
  const placeholders = new Proxy({}, { get: (_, slot) => (...args) => {
    engine.deferredCalls.push(Number(slot));
    if (!linked) {
      if (!deferred) throw new Error(`deferred function called (table slot ${slot})`);
      new WebAssembly.Instance(deferred, { primary: exports });
      linked = true;
    }
    return Object.values(exports).find((x) => x instanceof WebAssembly.Table).get(Number(slot))(...args);
  } });
  const module = await SWIPL({
    arguments: [],
    locateFile: (f) => path.join(home, f),
    print, printErr: print,
    instantiateWasm: (imports, receive) => {
      const all = new Proxy(imports, { get: (t, m) => (m === 'placeholder.deferred' ? placeholders : t[m]) });
      WebAssembly.instantiate(wasm, all).then((instance) => {
        exports = instance.exports;
        engine.memory = Object.values(exports).find((x) => x instanceof WebAssembly.Memory);
        receive(instance, wasm);
      });
      return {};
    },
    preRun: [(M) => {
      const initialise = M._PL_initialise;
      M._PL_initialise = function (...args) {
        const ptr = M._malloc(state.length);
        new Uint8Array(engine.memory.buffer, ptr, state.length).set(state);
        if (!M._PL_set_resource_db_mem(ptr, state.length)) throw new Error('not a valid saved state');
        return initialise.apply(this, args);
      };
    }],
  });
  engine.prolog = module.prolog;
  engine.ask = async ({ verb, params, raw, limit }) => {
    const payload = raw ?? JSON.stringify({ v: 1, id: 'x', verb, params });
    let answer = null;
    try {
      await engine.prolog.forEach('set_prolog_flag(stack_limit, Limit), browser_dispatch(Verb, Payload, Json)',
        { Verb: verb, Payload: payload, Limit: limit ?? 256000000 },
        (b) => { answer ??= b.Json; }, { engine: true, heartbeat: 50000 });
    } catch (err) { answer = `threw: ${err?.message ?? err}`; }
    return answer;
  };
  return engine;
}

export const loadModule = (file) => new WebAssembly.Module(readFileSync(file));
