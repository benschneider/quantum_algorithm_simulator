// Compare exact public 64-address batches from two WebAssembly builds.
const fs = require("node:fs");
const paths = process.argv.slice(2);
const alternate = paths[2] === "--alternate";
const local = paths[2] === "--local";
const real = paths[2] === "--real";
if (alternate || local || real) paths.pop();
if (paths.length !== 2) throw new Error("Expected two module paths");
const engines = paths.map(path => {
  const mod = new WebAssembly.Module(fs.readFileSync(path));
  const imports = {};
  for (const {module, name} of WebAssembly.Module.imports(mod)) {
    (imports[module] ??= {})[name] = () => { throw new Error("Unexpected import " + name); };
  }
  return new WebAssembly.Instance(mod, imports).exports;
});
console.log("wires,case,trial,build,ms");
const cases = ["128","tilted","reroute","third","ring","triple","detach", "interleaved", "spectator", "zero", "one", "latejoin", "hub","unequal","real-forward","real-chain","real-tree","real-shuffle","real-mixed","real-triple","real-tail"];
for (const tilted of real ? [1,13,14,15,16,17,18,19,20] : local ? [1,7,8,9,10,11,12] : alternate ? [0,1,2,3,4,5,6] : [0, 1]) {
  for (const n of alternate || local || real ? [16, 20] : [12, 15, 16, 18, 20]) {
    let reference;
    for (let trial = -24; trial < 8; trial++) {
      for (const side of trial % 2 === 0 ? [0, 1] : [1, 0]) {
        const e = engines[side];
        const start = performance.now();
        const p = e.query(n, tilted);
        const elapsed = performance.now() - start;
        const bytes = Buffer.from(e.memory.buffer, p, 1024);
        reference ??= Buffer.from(bytes);
        if (!bytes.equals(reference)) throw new Error("Different output for " + n + "/" + tilted);
        if (trial >= 0) console.log([n, cases[tilted], trial, ["before", "after"][side], elapsed].join(","));
      }
    }
  }
}
