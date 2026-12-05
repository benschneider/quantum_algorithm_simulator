// Compare admission and full results for two wasm_rejoin modules.
const fs = require("node:fs");
const crypto = require("node:crypto");
function load(path) {
  const mod = new WebAssembly.Module(fs.readFileSync(path));
  const imports = {};
  for (const { module, name } of WebAssembly.Module.imports(mod)) {
    (imports[module] ??= {})[name] = () => { throw new Error(`Unexpected import ${name}`); };
  }
  return new WebAssembly.Instance(mod, imports).exports;
}

const mode = process.argv[4];
const rotated = mode === "--rotated";
const prefix = rotated || mode === "--prefix" || mode === "--order";
function* cases() {
  if (rotated) {
    for (const n of [16, 18, 20, 22]) yield [n, 8, 8];
    return;
  }
  if (mode === "--order") {
    for (const n of [12, 18, 22]) for (const k of [4, 5, 6, 7]) yield [n, k, 0];
    return;
  }
  for (const n of [12, 18]) {
    for (const kind of [0, 1, 2, 3]) {
      for (const extra of [1, 2, 8]) yield [n, kind, extra];
    }
  }
  for (const [kind, extra] of [[0, 1], [0, 8], [2, 8], [3, 8]]) yield [22, kind, extra];
}

const [base, candidate] = process.argv.slice(2, 4).map(load);
let count = 0;
const combined = crypto.createHash("sha256");
for (const args of cases()) {
  const denied = [[base, 2], [candidate, 2]];
  const accepted = [[base, 0], [candidate, 0], [candidate, 1]];
  (prefix ? accepted : denied).push([base, 1]);
  for (const [engine, policy] of denied) {
    if (engine.run(...args, policy) !== 0) throw new Error(`expected rejection for ${args}`);
  }
  let ref;
  for (const [engine, policy] of accepted) {
    const p = engine.run(...args, policy);
    if (!p || engine.len() <= 16 * 2 ** args[0]) throw new Error(`missing output for ${args}`);
    const bytes = Buffer.from(engine.memory.buffer, p, engine.len());
    if (!ref) ref = Buffer.from(bytes);
    if (!ref.equals(bytes)) throw new Error(`output differs for ${args}`);
  }
  combined.update(crypto.createHash("sha256").update(ref).digest());
  count++;
}
console.log(`Verified ${count} cases, combined SHA-256 ${combined.digest("hex")}`);

// Optional cross-platform check. Report amplitudes with differing zero
// signs separately, while requiring exact numerical values and shot bytes.
const nativeWorker = rotated || mode === "--prefix" ? process.argv[5] : (!prefix ? mode : null);
if (nativeWorker) {
  const { execFileSync } = require("node:child_process");
  const path = require("node:path");
  const os = require("node:os");
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "rejoin-"));
  const file = path.join(dir, "native");
  let signs = 0;
  try {
    for (const args of cases()) {
      const [n, k, extra] = args;
      const kind = k === 8 ? "rotated" : ["zero", "one", "plus", "three"][k];
      execFileSync(nativeWorker, [String(n), kind, String(extra), "tight", file],
                   { env: { ...process.env, RAYON_NUM_THREADS: "1" } });
      const native = fs.readFileSync(file);
      const ptr = candidate.run(...args, 1);
      const web = Buffer.from(candidate.memory.buffer, ptr, candidate.len());
      const end = 16 * 2 ** n;
      if (!ptr || native.length <= end || !native.subarray(end).equals(web.subarray(end))) {
        throw new Error(`cross-platform shots differ for ${args}`);
      }
      let count = 0;
      for (let i = 0; i < end; i += 16) {
        const a = native.readDoubleLE(i), b = native.readDoubleLE(i + 8);
        const c = web.readDoubleLE(i), d = web.readDoubleLE(i + 8);
        if (a !== c || b !== d) throw new Error(`cross-platform amplitude differs for ${args}`);
        if (!Object.is(a, c) || !Object.is(b, d)) count++;
      }
      if (count) console.log(`${n} wires, ${kind}, ${extra} extra gates, ${count} zero signs differ`);
      signs += count;
    }
  } finally {
    if (fs.existsSync(file)) fs.unlinkSync(file);
    fs.rmdirSync(dir);
  }
  console.log(`Cross-platform values and shots agree, ${signs} amplitudes differ in zero signs`);
}
