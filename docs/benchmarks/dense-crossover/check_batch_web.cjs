// Run the portable batch regression without a browser UI.
const fs = require("node:fs");
const mod = new WebAssembly.Module(fs.readFileSync(process.argv[2]));
const imports = {};
for (const { module, name } of WebAssembly.Module.imports(mod)) {
  (imports[module] ??= {})[name] = () => { throw new Error(`Unexpected import ${name}`); };
}
const wasm = new WebAssembly.Instance(mod, imports).exports;
if (wasm.verify_batch() !== 28) throw new Error("Incomplete batch");
console.log("28 portable batch results verified");
if (wasm.verify_angle_batch() !== 24) throw new Error("Incomplete angle batch");
console.log("24 portable angle results verified");
