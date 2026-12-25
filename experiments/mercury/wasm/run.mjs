// node wasm/run.mjs out/m2.mjs check tasks/check.txt   (same arguments as bin/m2)
import { pathToFileURL } from 'node:url';
const [, , mod, ...args] = process.argv;
const { default: create } = await import(pathToFileURL(mod));
await create({ arguments: args, thisProgram: 'search' });
