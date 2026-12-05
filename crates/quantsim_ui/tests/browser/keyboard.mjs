// Exercise the built site in an empty, local Chromium tab with remote debugging enabled.
// node tests/browser/keyboard.mjs http://127.0.0.1:8000/ http://127.0.0.1:9222
import assert from "node:assert/strict";
import { setTimeout as delay } from "node:timers/promises";

const [, , site, debuggerUrl] = process.argv;
const tab = await fetch(`${debuggerUrl}/json/new?about:blank`, { method: "PUT" }).then(r => r.json());
const socket = new WebSocket(tab.webSocketDebuggerUrl);
await new Promise(resolve => socket.addEventListener("open", resolve, { once: true }));
const pending = new Map();
let seq = 0;
socket.onmessage = ({ data }) => {
    const { id, result, error } = JSON.parse(data);
    if (pending.has(id)) {
        const { resolve, reject } = pending.get(id);
        pending.delete(id);
        if (error) reject(Error(error.message));
        else resolve(result);
    }
};
function send(method, params = {}) {
    const id = ++seq;
    return new Promise((resolve, reject) => {
        pending.set(id, { resolve, reject });
        socket.send(JSON.stringify({ id, method, params }));
    });
}
async function read(expression) {
    const { result, exceptionDetails } = await send("Runtime.evaluate", { expression, returnByValue: true });
    assert.equal(exceptionDetails, undefined);
    return result.value;
}
async function key(key, windowsVirtualKeyCode, modifiers = 0) {
    const params = { key, windowsVirtualKeyCode, modifiers, code: key === "E" ? "KeyE" : key };
    await send("Input.dispatchKeyEvent", { type: "keyDown", ...params, ...(key === "Enter" ? { text: "\r" } : {}) });
    await send("Input.dispatchKeyEvent", { type: "keyUp", ...params });
}
async function tabTo(id) {
    for (let i = 0; i < 24; i++) {
        if (await read("document.activeElement?.id") === id) return;
        await key("Tab", 9);
    }
    throw Error(`Cannot reach ${id} with Tab`);
}
async function press(id) {
    await tabTo(id);
    await key("Enter", 13);
}
async function field(id, text) {
    await tabTo(id);
    // DevTools sends the select-all editing command explicitly so wrapped
    // multiline JSON is replaced on both macOS and Linux.
    const select = { key: "a", code: "KeyA", windowsVirtualKeyCode: 65,
        modifiers: process.platform === "darwin" ? 4 : 2 };
    await send("Input.dispatchKeyEvent", { type: "keyDown", ...select, commands: ["selectAll"] });
    await send("Input.dispatchKeyEvent", { type: "keyUp", ...select });
    if (text) await send("Input.insertText", { text });
    else await key("Backspace", 8);
}
async function chooseGate(gate) {
    await tabTo("keyboard-gate");
    for (const letter of gate.toLowerCase()) {
        const upper = letter.toUpperCase();
        const params = { key: letter, code: "Key" + upper, windowsVirtualKeyCode: upper.charCodeAt(0) };
        await send("Input.dispatchKeyEvent", { type: "keyDown", ...params, text: letter });
        await send("Input.dispatchKeyEvent", { type: "keyUp", ...params });
    }
    assert.equal(await read("document.activeElement.value"), gate);
}
const status = () => read('document.querySelector("#keyboard-result").textContent');
async function announced(pattern) {
    const message = await status();
    assert.match(message, pattern);
    const { nodes } = await send("Accessibility.getFullAXTree");
    const live = nodes.find(n => n.role?.value === "status" && !n.ignored);
    assert.ok(live?.properties?.some(p => p.name === "live" && p.value.value === "polite"));
    // Test the announcement on the live region's own text node.
    assert.ok(nodes.some(n => n.parentId === live.nodeId && !n.ignored && n.name?.value === message));
}
try {
    await send("Page.navigate", { url: site });
    let ready = false;
    for (let i = 0; i < 300; i++) {
        ready = await read('document.querySelector("#keyboard-open")?.disabled === false');
        if (ready) break;
        await delay(100);
    }
    assert.ok(ready, "WebAssembly startup");
    await key("E", 69, 9); // Alt+Shift+E also opens the dialog from inside the canvas.
    assert.ok(await read('document.querySelector("#keyboard-editor").open'));
    await press("keyboard-place"); // Default H on wire 0, step 1.
    assert.match(await status(), /Placed H/);
    await chooseGate("CX");
    await field("keyboard-wires", "0,1");
    await field("keyboard-step", "2");
    await press("keyboard-place");
    assert.match(await status(), /Placed CX/);
    await press("keyboard-place");
    assert.match(await status(), /conflicts/);
    await press("keyboard-next");
    assert.match(await status(), /Step 1.*00 50.0000%, 01 50.0000%/);
    await press("keyboard-next");
    assert.match(await status(), /Step 2.*00 50.0000%, 11 50.0000%/);
    assert.match(await status(), /Full statevector readout/);
    const { nodes } = await send("Accessibility.getFullAXTree");
    assert.ok(nodes.some(n => n.role?.value === "dialog" && n.name?.value === "Keyboard editor"));
    assert.ok(nodes.some(n => n.role?.value === "status" && !n.ignored));
    assert.ok(nodes.some(n => n.name?.value?.includes("11 50.0000%") && !n.ignored));
    await press("keyboard-previous");
    assert.match(await status(), /Step 1.*01 50.0000%/);
    await chooseGate("Ry");
    await field("keyboard-wires", "0");
    await field("keyboard-parameter", "3.14159265");
    await field("keyboard-step", "3");
    await press("keyboard-place");
    assert.match(await status(), /Placed Ry/);
    await press("keyboard-next");
    await press("keyboard-next");
    assert.match(await status(), /Step 3.*01 50.0000%, 10 50.0000%/);

    await press("keyboard-import-open");
    await field("keyboard-json", "{");
    await press("keyboard-import");
    await announced(/JSON parse error/);
    const op = (id, qubits, params = []) => ({id, qubits, params});
    const steps = [[op("H", [0])]];
    for (const q of [...Array.from({length: 15}, (_, i) => i + 1), 21]) {
        steps.push([op("CX", [0, q])]);
    }
    steps.push([op("ZPow", [0], [0.25])], [op("H", [0])],
        [op("CX", [1, 21])], [op("CX", [0, 21])]);
    await field("keyboard-json", JSON.stringify({num_qubits: 22, steps}));
    await press("keyboard-import");
    await announced(/Loaded circuit\. 22 wires\. 21 steps/);
    await field("keyboard-limit", "1");
    await press("keyboard-run");
    await announced(/Simulation failed: Step 16, gate 1: Gate CX.*1048576-byte grouped dense-buffer limit/);
    await press("keyboard-previous");
    await announced(/Step 20\. Wire 0, probability of one: 50\.0000%.*Planned Clifford prefix.*Used Clifford prefix with a final one-wire basis change/);
    await field("keyboard-limit", "");
    await press("keyboard-run");
    await announced(/Step 21\. Wire 0, probability of one: 50\.0000%.*Planned .*Used Grouped state/);

    // Crossing Bell pairs behind an obscured zero preparation make a real
    // MPS trial replay with grouped evolution. The report names both routes.
    const hadamards = Array.from({length: 32}, (_, q) => op("H", [q]));
    const crossing = [hadamards, hadamards];
    for (let q = 1; q < 32; q++) crossing.push([op("CRz", [q - 1, q], [0.125])]);
    for (let q = 0; q < 16; q += 2) crossing.push([op("H", [q])], [op("CX", [q, q + 1])]);
    for (let pair = 1; pair < 8; pair++) {
        for (let q = 2 * pair - 1; q >= pair; q--) crossing.push([op("SWAP", [q, q + 1])]);
    }
    await field("keyboard-json", JSON.stringify({num_qubits: 32, steps: crossing}));
    await press("keyboard-import");
    await announced(/Loaded circuit\. 32 wires/);
    await press("keyboard-run");
    await announced(/Wire 0, probability of one: 50\.0000%.*Planned paired-site MPS\. Used Grouped state.*replayed after MPS trial/);
    await key("Escape", 27);
    assert.equal(await read("document.activeElement.id"), "keyboard-open");
    console.log("Passed keyboard placement, Bell readout, wide solver selection, budget refusal and MPS replay in the accessibility tree.");
} finally {
    socket.close();
    await fetch(`${debuggerUrl}/json/close/${tab.id}`);
}
