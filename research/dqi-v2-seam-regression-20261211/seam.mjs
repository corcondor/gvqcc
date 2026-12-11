// Offline DQI seam verifier. No physical judge, phase oracle, or gate count.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
const modulus=0x1053, size=4096;
function mul(a,b) {
  let z=0;
  for (;b;b>>>=1) {if(b&1)z^=a;a<<=1;if(a&size)a^=modulus;}
  return z;
}
function pow(a,n) {let v=1;for(;n;n>>>=1,a=mul(a,a))if(n&1)v=mul(v,a);return v;}
function inv(a) {assert(a!==0);return pow(a,4094);}
function trace(a) {let v=0;for(let i=0;i<12;i++,a=mul(a,a))v^=a;return v;}
const trim=a=>a.slice(0,a.findLastIndex(x=>x!==0)+1);
const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)^(b[i]??0)));
const scale=(a,b)=>trim(a.map(x=>mul(x,b)));
function prod(a,b) {
  if(!a.length||!b.length)return [];
  const c=Array(a.length+b.length-1).fill(0);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]^=mul(a[i],b[j]);
  return trim(c);
}
function rem(p,q) {
  const C=trim(p); assert(q.length);
  const d=q.length-1,g=inv(q[d]);
  while(C.length>q.length-1){
    const a=mul(C.at(-1),g),s=C.length-q.length;
    for(let j=0;j<q.length;j++) C[s+j]^=mul(a,q[j]);
    while(C.at(-1)===0)C.pop();
  }
  return C;
}
function gcd(a,b) {while(b.length)[a,b]=[b,rem(a,b)];return a;}
const fieldWords=a=>Array.isArray(a)&&a.every(x=>Number.isInteger(x)&&x>=0&&x<size);
function verify({S,C,N}) {
  if(!fieldWords(S)||S.length!==70||!fieldWords(C)||!fieldWords(N))throw new Error('Expected 70 syndrome words and GF(4096) polynomial coefficients');
  C=trim(C);N=trim(N);
  if(!C.length||C[0]===0||C.length>36||(N.length>0&&N.length>=C.length))return {ok:false,fault:'degree_or_zero_constant'};
  const residual=add(prod(C,S),N).slice(0,70);
  const at=residual.findIndex(x=>x!==0);
  if(at>=0)return {ok:false,fault:'key_equation',syndrome_word:at+1,residual:residual[at]};
  if(gcd(C,N).length!==1)return {ok:false,fault:'not_reduced'};
  // C divides X^(4096)-X iff all roots are simple and in GF(4096).
  const x=rem([0,1],C);let xq=x;
  for(let j=0;j<12;j++)xq=rem(prod(xq,xq),C);
  if(add(xq,x).length)return {ok:false,fault:'not_split_squarefree'};
  return {ok:true,degree:C.length-1};
}
function solve(input,b) {
  const n=input.length,H=input.map((r,i)=>[...r,b[i]]);
  for(let k=0;k<n;k++){
    const p=H.findIndex((r,i)=>i>=k&&r[k]!==0);assert(p>=0);
    [H[k],H[p]]=[H[p],H[k]];
    const c=inv(H[k][k]);for(let j=k;j<=n;j++)H[k][j]=mul(H[k][j],c);
    for(let i=0;i<n;i++)if(i!==k&&H[i][k]){
      const d=H[i][k];for(let j=k;j<=n;j++)H[i][j]^=mul(H[k][j],d);
    }
  }
  return H.map(r=>r[n]);
}
function fixtures(){
  const labels=Array.from({length:70},(_,i)=>i+2);
  const rows=labels.map(x=>({label:x,amplitude:inv(mul(x,labels.filter(y=>x!==y).reduce((p,y)=>mul(p,x^y),1)))}));
  function pack(support){
    const S=Array.from({length:70},(_,i)=>support.reduce((s,a)=>s^mul(a.amplitude,pow(a.label,i+1)),0));
    const C=support.reduce((c,a)=>prod(c,[1,a.label]),[1]);
    const N=prod(C,S).slice(0,35);
    assert.deepEqual(verify({S,C,N}),{ok:true,degree:35});
    const gauge=1961;
    assert(verify({S,C:scale(C,gauge),N:scale(N,gauge)}).ok);
    const phase=trace(mul(32,support.find(a=>a.label===2)?.amplitude??0)); 
    return {weight:35,support,S,C,N,phase};
  }
  const A=pack(rows.slice(0,35)), B=pack(rows.slice(35));
  assert.deepEqual(A.S.slice(0,69),B.S.slice(0,69));
  assert.deepEqual([A.S[0],A.S[68],A.S[69],B.S[69],A.phase,B.phase],[2079,3103,2737,2736,1,0]);
  assert.deepEqual(verify({S:B.S,C:A.C,N:A.N}),{ok:false,fault:'key_equation',syndrome_word:70,residual:1});
  assert.deepEqual(verify({S:A.S,C:B.C,N:B.N}),{ok:false,fault:'key_equation',syndrome_word:70,residual:1});
  const H=Array.from({length:35},(_,i)=>A.S.slice(i,i+35));
  const unit=Array(34).fill(0).concat(1);
  const sensitivity=solve(H,unit);
  assert.deepEqual(A.C.slice(1).reverse().map((x,i)=>x^B.C[35-i]),sensitivity);
  assert.deepEqual(solve(H,A.S.slice(35)),A.C.slice(1).reverse());
  assert.deepEqual(solve(H,B.S.slice(35)),B.C.slice(1).reverse());
  // Nonminimal pair can pass the congruence. Do not let it pass the seam verifier.
  const repeated=[1,6,9];
  assert.deepEqual(verify({S:Array(70).fill(0),C:repeated,N:[]}),{ok:false,fault:'not_reduced'});
  assert(verify({S:Array(70).fill(0),C:[1],N:[]}).ok);
  return {modulus,mask_trace_dual:[{label:2,coefficient:32}],A,B,
    forward_monic_locator_delta_for_unit_change_in_S70:sensitivity,
    changed_monic_locator_coefficients:sensitivity.filter(Boolean).length};
}
const f=fixtures();
if(process.argv[2]==='--fixture')console.log(JSON.stringify(f,null,2));
else if(process.argv[2]==='--check'){
  const result=verify(JSON.parse(readFileSync(process.argv[3],'utf8')));
  console.log(JSON.stringify(result));if(!result.ok)process.exitCode=1;
}else console.log(JSON.stringify({shared_prefix:69,S70:[f.A.S[69],f.B.S[69]],phase:[f.A.phase,f.B.phase],changed_monic_locator_coefficients:f.changed_monic_locator_coefficients}));
