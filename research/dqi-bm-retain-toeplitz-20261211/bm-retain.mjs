// Exact CPU reference for a prescribed all-retain BM block. Not a KMB or cost result.
import assert from 'node:assert/strict';
const roots=[315,2369,3497,2148,618,1792,1406,2169,2363,659,91,1558,3696,3883,1262,2168,2924,3400,1347,626,240,58,1356,3796,2308,952,2108,3563,3211,579,1993,3616,3206,3551,3809];
function mul(x,y) {
  let a=0;
  for (; y; y>>>=1) {if (y&1) a^=x; x<<=1; if (x&4096) x^=0x1053;}
  return a;
}
function pow(x,k) {let a=1; for (;k;k>>>=1,x=mul(x,x)) if (k&1) a=mul(a,x); return a;}
function inv(x) {assert.notEqual(x,0); return pow(x,4094);}
const w=roots.map(x=>inv(roots.filter(y=>y!==x).reduce((p,y)=>mul(p,x^y),1)));
const amplitudes=w.map((z,i)=>mul(z,inv(roots[i])));
const S=Array.from({length:70},(_,k)=>w.reduce((u,z,i)=>u^mul(z,pow(roots[i],k)),0));
// S[n] is the physical syndrome S_(n+1).
const delta=(C,n)=>C.reduce((u,z,k)=>u^mul(z,S[n-k]??0),0);
const ev=(C,x)=>C.reduceRight((u,z)=>mul(u,x)^z,0);
const degree=C=>C.findLastIndex(x=>x!==0);
function shiftAdd(C,B,m,a) {
  for(let k=0;k<B.length;k++) if(B[k]) {
    assert(m+k<C.length);
    C[m+k]^=mul(a,B[k]);
  }
}
assert.deepEqual(S.slice(0,35),Array(34).fill(0).concat(1));
assert.deepEqual(S.slice(35),[2119,424,1957,2498,148,2948,353,989,3288,1081,1355,3279,1277,2668,1110,3168,3055,2817,3028,1088,380,1152,3028,615,2899,1961,421,651,3046,3674,1184,214,3709,3749,2944]);
const C=Array(71).fill(0); C[0]=1;
let B=C.slice(),j=-1,b=1,counter=0;
const tape=[];
for(let n=0;n<70;n++){
  const d=delta(C,n);
  if (!d) {counter++; continue;}
  const before=C.slice(), oldB=B, oldBdelta=b, oldJ=j;
  const g=mul(d,inv(b)), shift=n-j;
  shiftAdd(C,B,shift,g);
  if (oldJ>=0) assert.equal(delta(C,n),0);
  // Signed-counter branch rule in Gu et al., SI Eq. 33.
  if (counter>=0){
    counter=-counter;
    B=before;b=d;j=n;
    tape.push({round:n+1,kind:'replace',d,g});
  }else {
    counter++;
    tape.push({round:n+1,kind:'retain',d,g,shift,oldB,oldBdelta,oldJ,before,after:C.slice()});
  }
}
assert.deepEqual(tape.filter(r=>r.kind==='replace').map(r=>r.round),[35,70]);
const retain=tape.filter(r=>r.kind==='retain');
assert.deepEqual(retain.map(r=>r.round),Array.from({length:34},(_,k)=>36+k));
assert.deepEqual(retain.slice(0,2).map(r=>r.d),[2119,2450]);
assert.equal(degree(C),35);
assert.equal(roots.filter(x=>ev(C,inv(x))===0).length,35);
const initial=retain[0].before, basis=retain[0].oldB, pivot=retain[0].oldJ, start=retain[0].round-1, count=retain.length;
const D=Array.from({length:count},(_,k)=>delta(basis,pivot+k));
function block(input) {
  const u=Array.from({length:count},(_,k)=>delta(input,start+k));
  const gamma=[];
  for(let k=0;k<count;k++) {
    let z=u[k];
    for(let i=0;i<k;i++) z^=mul(gamma[i],D[k-i]);
    gamma.push(mul(z,inv(D[0])));
  }
  const end=input.slice();
  for(let i=0;i<count;i++) shiftAdd(end,basis,start-pivot+i,gamma[i]);
  return {end,gamma};
}
const actual=block(initial);
assert.deepEqual(actual.gamma,retain.map(r=>r.g));
assert.deepEqual(actual.end,retain.at(-1).after);
const reverse=actual.end.slice();
for(let i=count-1;i>=0;i--) shiftAdd(reverse,basis,start-pivot+i,actual.gamma[i]);
assert.deepEqual(reverse,initial);
for(let q=0;q<count;q++){
  const altered=initial.slice(), coefficient=actual.gamma[q]===1?2:1;
  shiftAdd(altered,basis,start-pivot+q,coefficient);
  assert.equal(degree(altered),degree(initial));
  const result=block(altered);
  assert.deepEqual(result.end,actual.end);
  assert.deepEqual(result.gamma,actual.gamma.map((g,k)=>k===q?g^coefficient:g));
  assert(result.gamma.every(x=>x!==0));
}
const report={weight:35,retain_rounds:count,collision_directions_checked:count,restoration_from_full_history:true,
  first_retain_discrepancies:retain.slice(0,2).map(r=>r.d)};
if(process.argv.includes('--json')) console.log(JSON.stringify({...report,roots,amplitudes,S,gamma:actual.gamma},null,2));
else console.log(JSON.stringify(report));
