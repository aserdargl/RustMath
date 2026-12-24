import init, { solve_universal_json } from "./pkg/rustmath_wasm.js";

self.onmessage = async ({ data }) => {
  try {
    await init();
    self.postMessage({ answer: JSON.parse(solve_universal_json(data)) });
  } catch (error) {
    self.postMessage({ error: String(error) });
  }
};
