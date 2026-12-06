// One optimized WebAssembly instance per process block. Timing stays inside
// worker_cost except for the monotonic clock import at phase boundaries.
import fs from 'node:fs';
import readline from 'node:readline';
import { performance } from 'node:perf_hooks';

const mod = new WebAssembly.Module(fs.readFileSync(process.argv[2]));
const imports = {env: {now: () => performance.now()}};
for (const {module,name} of WebAssembly.Module.imports(mod)) {
  (imports[module] ??= {})[name] ??= () => { throw Error(name); };
}
const w = new WebAssembly.Instance(mod,imports).exports;
for await (const line of readline.createInterface({input:process.stdin})) {
  const [fixture, shots, budget] = JSON.parse(line);
  const buf = Buffer.from(fixture);
  const start = w.input(buf.length);
  new Uint8Array(w.memory.buffer,start,buf.length).set(buf);
  const out = w.run(shots,budget);
  console.log(JSON.stringify(Buffer.from(w.memory.buffer,out,w.length()).toString()));
}
