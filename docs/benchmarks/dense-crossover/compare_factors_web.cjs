// Compare two wasm_factors.rs modules using the same seeds as the native sweep.
const fs = require("node:fs");
const names = ["boundary", "matrix", "coupled", "exchange"];
const widths = [[2, 4, 8, 10, 12, 15, 16], [10, 12, 15, 16], [4, 10, 16], [10, 12, 16]];
if (process.env.INCLUDE_PHASE === "1") {
  names.push("phase");
  widths.push([8, 9, 12, 16]);
}
const seeds = [53, 197, 311];
const paths = process.argv.slice(2);
if (paths.length !== 2) throw new Error("Expected two module paths");
const engines = paths.map(path => {
  const mod = new WebAssembly.Module(fs.readFileSync(path));
  const imports = {};
  for (const { module, name } of WebAssembly.Module.imports(mod)) {
    (imports[module] ??= {})[name] = () => { throw new Error(`Unexpected import ${name}`); };
  }
  return new WebAssembly.Instance(mod, imports).exports;
});
console.log("fixture,n,seed,build,trial,ms");
for (let family = 0; family < names.length; family++) {
  let checked = 0;
  for (const n of new Set([...widths[family], 8, 12, 16])) {
    for (const seed of seeds) {
      for (const depth of [2 * n - 1, 2 * n + 20, 2 * n + 149]) {
        const [before, after] = engines.map(e => {
          const p = e.test_case(n, seed, depth, family);
          return Buffer.from(e.memory.buffer, p, e.len());
        });
        if (before.length <= 16 * 2 ** n || !before.equals(after)) {
          throw new Error(`Different output for ${names[family]}, n=${n}, seed=${seed}, depth=${depth}`);
        }
        checked++;
      }
    }
  }
  console.error(`${names[family]} verified ${checked} prefixes`);
  for (const [n, reps] of [[8, 50], [12, 8], [16, 1]]) {
    for (let trial = -2; trial < 4; trial++) {
      for (const seed of seeds) {
        for (const side of trial % 2 === 0 ? [0, 1] : [1, 0]) {
          const start = performance.now();
          for (let i = 0; i < reps; i++) engines[side].test_case(n, seed, 2 * n + 149, family);
          const ms = (performance.now() - start) / reps;
          if (trial >= 0) console.log([names[family], n, seed, ["base", "final"][side], trial, ms].join(","));
        }
      }
    }
  }
}
