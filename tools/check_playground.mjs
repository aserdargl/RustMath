// Check the actual files that ship, including all exports imported by the HTML.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { join } from "node:path";
import { pathToFileURL } from "node:url";

const root = process.argv[2];
const html = await readFile(join(root, "index.html"), "utf8");
const match = html.match(/import init,\s*\{([^}]+)\}\s*from "([^"]+)"/);
assert.ok(match, "Missing playground import");
const bindings = await import(pathToFileURL(join(root, match[2])));
for (const name of match[1].split(",").map(s => s.trim()).filter(Boolean)) {
  assert.equal(typeof bindings[name], "function", name);
}
const module = await readFile(join(root, "pkg", "rustmath_wasm_bg.wasm"));
bindings.initSync({ module });
assert.equal(bindings.evaluate_decimal_rounded("sqrt(2)^2/4", 0, "{}", "half-even"), "0");
const editor = new bindings.WasmMathEditor("1+2");
assert.equal(editor.evaluate(), "3");
assert.match(editor.render_svg(28), /<svg/);
const simplified = bindings.simplify_formula_latex(editor.to_latex());
const theorem = bindings.lean4_identity_theorem_wasm(editor.to_latex(), simplified, "playground_thm");
assert.match(theorem, / = \(3 : ℝ\) := by/);
editor.free();
const curve = JSON.parse(bindings.sample_plot_2d_json("x^2", "x", -1, 1, 20, "{}"));
assert.ok(curve.xs.length > 0 && curve.ys.length === curve.xs.length);
// The browser has no threads, so recursive solvers must run in place.
const solved = JSON.parse(bindings.solve_steps_json("x^2 - 5x + 6 = 0", "x"));
assert.match(JSON.stringify(solved), /x_\{1\} = 2.*x_\{2\} = 3/);
const integral = new bindings.WasmMathEditor("\\int_0^1 x e^x \\, dx");
assert.equal(integral.evaluate(), "≈ 1");
integral.free();
