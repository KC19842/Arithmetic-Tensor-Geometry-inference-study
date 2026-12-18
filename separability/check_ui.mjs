/* Optional Node check of the offline calculator against all archived threshold rows. */
import fs from "node:fs";
import vm from "node:vm";
import assert from "node:assert/strict";
const text = path => fs.readFileSync(new URL(path, import.meta.url), "utf8");
const html = text("explore.html");
const script = html.split("<script>")[1].split("</script>")[0];
const controls = {};
for(const m of html.matchAll(/id="([^"]+)"/g)) controls[m[1]] = {};
const document = {getElementById(id){assert.ok(controls[id]);return controls[id];},querySelectorAll(){return [];}};
const context = vm.createContext({document});
vm.runInContext(script, context);
let checks = 0;
function run(args, cap=false) {
  const t = context.calculate(args,cap);
  const [e,num,mod,j] = t.rows;
  for(const other of [num,mod]) {
    assert.equal(e.spectral,other.spectral);
    assert.equal(e.wire,other.wire);
  }
  if (cap || args[2]<args[1]) {
    assert.equal(j.spectral,e.spectral);
    assert.equal(j.wire,e.wire);
  }
  ++checks;
  return j;
}
for(const line of text("results/minimal_spans.csv").trim().split(/\r?\n/).slice(1)) {
  const [d,w,p,q,sp,sq,winner,wp,wq,path] = line.split(",");
  const args = [+d,26,26,+w,+p,+w+1,+q];
  const j = run(args);
  assert.equal(j.spectral,winner==="tie"?"Tie":winner);
  assert.equal(j.wire,path==="tie"?"Tie":path);
  assert.ok(Math.abs(j.p.value - +sp)<1e-8 && Math.abs(j.r.value - +sq)<1e-8);
  assert.ok(Math.abs(j.p.path - +wp)<1e-8 && Math.abs(j.r.path - +wq)<1e-8);
  run(args,true);
  args[2]=25;
  run(args);
}
for (const [key,expected] of Object.entries({binary:"reverses",sixteen:"reverses",difference:"disagree",precision:"same"})) {
  context.preset(key);
  assert.ok(controls.verdict.textContent.includes(expected));
  assert.equal(controls.spectral.innerHTML.split("<tr>").length,5);
  controls.cap.checked=true;
  context.render();
  assert.ok(controls.verdict.textContent.includes("same"));
}
assert.equal(run([2,1,1,4,1,5,1]).spectral,"Tie");
assert.equal(run([16,26,26,102,51,102,51]).spectral,"Tie");
assert.equal(run([16,26,26,160,80,160,1]).wire,"Q");
console.log("Calculator verified on", checks, "comparisons and all presets.");
