// Node.js executable algebra regressions. No KMB, width, or paid claim.
// Run: node regression.mjs [--json]
// For the scope, mask convention, and integration gate, see SEAM_REGRESSION_JA.md.
import assert from 'node:assert/strict';
const poly = 0x1053, size = 4096;
function mul(a,b) {
  let r=0;
  for (;b;b>>>=1) { if (b&1) r^=a; a<<=1; if (a&size) a^=poly; }
  return r;
}
function pow(a,n) {
  let z=1;
  for (;n;n>>>=1,a=mul(a,a)) if (n&1) z=mul(z,a);
  return z;
}
function inv(x) { assert.notEqual(x,0); return pow(x,4094); }
function trace(x) {
  let z=0;
  for (let i=0;i<12;i++,x=mul(x,x)) z^=x;
  assert(z===0||z===1);
  return z;
}
function range(a,b) { return Array.from({length:b-a+1},(_,i)=>a+i); }
function product(xs) { return xs.reduce(mul,1); }
function pair(t) {
  const anchors=range(1,34), outside=range(35,34+2*t);
  const rows=outside.map(x=>{
    const P=product(anchors.map(a=>x^a));
    const v=inv(product(outside.filter(y=>y!==x).map(y=>x^y)));
    const w=mul(v,inv(P));
    return {x,w,amplitude:mul(w,inv(x)),v};
  });
  const calc=half=>{
    const moment=(key,j)=>half.reduce((z,r)=>z^mul(r[key],pow(r.x,j)),0);
    return {support:half.map(({x,amplitude})=>({x,amplitude})),
      raw_s1_through_s70:range(0,69).map(j=>moment('w',j)),
      residual_j0_through_j69:range(0,69).map(j=>moment('v',j)),
      anchor_phase:0, trace_dual_full_phase:trace(half.find(r=>r.x===35)?.w??0)};
  };
  const a=calc(rows.slice(0,t)), b=calc(rows.slice(t));
  const first=2*t-1, ra=a.residual_j0_through_j69, rb=b.residual_j0_through_j69;
  assert.deepEqual(ra.slice(0,first),rb.slice(0,first));
  assert.equal(ra[first]^rb[first],1);
  return {weight:t,first_differing_residual_index:first,
          raw_moments_differ:a.raw_s1_through_s70.filter((x,i)=>x!==b.raw_s1_through_s70[i]).length,
          phase_difference:a.trace_dual_full_phase^b.trace_dual_full_phase,a,b};
}
function prod(A,B) {
  const C=Array(A.length+B.length-1).fill(0);
  for (const [i,a] of A.entries()) for (const [j,b] of B.entries()) C[i+j]^=mul(a,b);
  return C;
}
function sum(A,B) { return range(0,Math.max(A.length,B.length)-1).map(i=>(A[i]??0)^(B[i]??0)); }
function ev(A,x) { return A.reduceRight((z,a)=>mul(z,x)^a,0); }
function wronskian(A,D) { return prod(A,D).filter((_,i)=>i%2).map(a=>pow(a,2048)); }
// The coefficient trick works because (sum c_i X^i)^2 = sum c_i^2 X^(2i).
let cases=0, zero=0, omittedScaleMismatch=0;
for (const t of range(1,35)) {
  const roots=range(35,34+t);
  const D=roots.reduce((p,x)=>prod(p,[x,1]),[1]);
  for (const i of range(1,12)) {
    const A=[(i*129)^t,241^i,31^t], Q=[9^t,i*21,28,128^i];
    const alpha=29+i,beta=88+t,scale=mul(alpha,beta);
    const C=wronskian(A,D), shifted=wronskian(sum(A,prod(Q,D)),D);
    const changed=wronskian(A.map(x=>mul(alpha,x)),D.map(x=>mul(beta,x)));
    for (const x of roots) {
      const c=ev(C,x), cc=ev(changed,x);
      assert.equal(ev(shifted,x),c);
      assert.equal(mul(cc,cc),mul(scale,mul(c,c)));
      cases++;
      if (!c) { zero++; continue; }
      const w=inv(mul(c,c)), uncorrected=inv(mul(cc,cc));
      assert.equal(w,mul(scale,uncorrected));
      if (uncorrected!==w) omittedScaleMismatch++;
    }
  }
}
const fixtures=[pair(19),pair(35)];
assert.equal(fixtures[0].raw_moments_differ,70);
assert.deepEqual(fixtures[0].a.residual_j0_through_j69.slice(37,38),[2616]);
assert.deepEqual(fixtures.reduce((o,p)=>o.concat([p.a.trace_dual_full_phase,p.b.trace_dual_full_phase]),[]).slice(0,2),[1,0]);
const wronskian_checks={cases,zero,omittedScaleMismatch};
if (process.argv.includes('--json')) console.log(JSON.stringify({modulus:poly,fixtures,wronskian_checks},null,2));
else console.log(JSON.stringify({fixtures:fixtures.map(({weight,first_differing_residual_index,raw_moments_differ,phase_difference})=>({weight,first_differing_residual_index,raw_moments_differ,phase_difference})),wronskian_checks}));
