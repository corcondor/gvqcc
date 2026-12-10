// SPDX-License-Identifier: Apache-2.0
// Standalone CPU research; no physical KMB, Native, or official result.
// Field convention and prior DQI lineage: Syed Asad Ali, preserve upstream attribution.
const N=4095,M=4096,E=new Int32Array(2*N),L=new Int32Array(M);
E[0]=1;for(let i=0;i<N;i++){if(i)E[i]=(E[i-1]<<1)^((E[i-1]&2048)?0x1053:0);E[i+N]=E[i];L[E[i]]=i}
const divisors=Array.from({length:N},(_,i)=>i+1).filter(i=>N%i===0);const interpCache=new Map();let rng=0x6ff1329a;
function mul(a,b){return a&&b?E[L[a]+L[b]]:0}

function pow(a,k){if(!k)return 1;if(!a)return 0;let j=L[a]*k%N;return E[j<0?j+N:j]}

function trace(a){let t=0;for(let i=0;i<12;i++){t^=a;a=mul(a,a)}if(t>1)throw Error("trace");return t}

function fft(v,sgn=1){const n=v.length;if(n===1)return [v[0]];let p=2;while(n%p)p++;const k=n/p,omega=E[((sgn*N/n)%N+N)%N],h=Array.from({length:p},(_,j)=>fft(Array.from({length:k},(_,t)=>v[j+p*t]),sgn));let out=new Int32Array(n);for(let i=0;i<n;i++){let s=0;for(let j=0;j<p;j++)s^=mul(h[j][i%k],pow(omega,i*j));out[i]=s}return Array.from(out)}

function cyclicConv(a,b,n){let A=fft(Array.from({length:n},(_,i)=>a[i]||0)),B=fft(Array.from({length:n},(_,i)=>b[i]||0));return fft(A.map((x,i)=>mul(x,B[i])),-1)}

function evaluate(p,x){let a=0;for(let j=p.length-1;j>=0;j--)a=mul(a,x)^p[j];return a}

function interpolation(n){
 if(interpCache.has(n))return interpCache.get(n);
 const xs=Array.from({length:n},(_,i)=>E[i]);let g=[1];
 for(const x of xs){const h=Array(g.length+1).fill(0);for(let j=0;j<g.length;j++){h[j]^=mul(x,g[j]);h[j+1]^=g[j]}g=h}
 const columns=xs.map(x=>{let q=Array(n).fill(0);q[n-1]=1;for(let j=n-2;j>=0;j--)q[j]=g[j+1]^mul(x,q[j+1]);if((g[0]^mul(x,q[0]))!==0)throw Error("div");let z=evaluate(q,x);if(!z)throw Error("nodes");z=pow(z,-1);return q.map(v=>mul(v,z))});
 const result={xs,columns};interpCache.set(n,result);return result;
}

function fullConv(a,b){const d=a.length+b.length-1,{xs,columns}=interpolation(d),v=xs.map(x=>mul(evaluate(a,x),evaluate(b,x))),out=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)out[j]^=mul(v[i],columns[i][j]);return out}

function bm(S){let A=[1,...Array(70).fill(0)],B=A.slice(),r=0,g=1,b=1,products=0,inverses=0;for(let k=0;k<S.length;k++){let d=S[k];for(let i=1;i<=r;i++){d^=mul(A[i],S[k-i]);if(A[i]&&S[k-i]&&A[i]!==1&&S[k-i]!==1)products++}if(!d){g++;continue}const old=A.slice(),c=mul(d,pow(b,-1));inverses+=b!==1;products+=d!==1&&b!==1;for(let j=0;j+g<=70;j++)if(B[j]){A[j+g]^=mul(c,B[j]);if(c!==1&&B[j]!==1)products++}if(2*r<=k){r=k+1-r;B=old;b=d;g=1}else g++}return {F:A.slice(0,r+1),r,products,inverses}}

function numerator(F,S){const r=F.length-1;if(!r)return {U:[],products:0};if(r===1)return {U:[S[0]],products:0};return {U:fullConv(F,S.slice(0,r)).slice(0,r),products:2*r}}

function reciprocal(F,len){let q=[1],products=0,rounds=[];while(q.length<len){const m=q.length,n=Math.min(2*m,len),qs=q.map(x=>mul(x,x)),Q=q.concat(Array(n-m).fill(0));for(let parity=0;parity<2;parity++){const a=F.filter((_,i)=>i%2===parity),lo=Math.max(0,Math.ceil((m-parity)/2)),hi=Math.floor((n-1-parity)/2);if(lo>hi||!a.length)continue;const base=Math.max(0,lo-(a.length-1)),last=Math.min(m-1,hi),part=qs.slice(base,last+1),h=part.length;let pairs=0;for(let j=lo;j<=hi;j++)for(let k=0;k<a.length;k++)if(j-k>=0&&j-k<m&&(parity||k!==0)&&j-k!==0)pairs++;const maxdeg=h+a.length-2,d=divisors.find(z=>z>=h&&z>=a.length&&z>maxdeg-(lo-base)&&z>hi-base),dd=h+a.length-1;
let c,kind,cost;if(pairs<=Math.min(d??Infinity,dd)){kind="schoolbook";cost=pairs;c=null}else if((d??Infinity)<=dd){kind="cyclic";cost=d;c=cyclicConv(a,part,d)}else{kind="interpolation";cost=dd;c=fullConv(a,part)}
for(let j=lo;j<=hi;j++){let x=0;if(c)x=c[j-base];else for(let k=0;k<a.length;k++)if(j-k>=0&&j-k<m)x^=mul(a[k],qs[j-k]);Q[2*j+parity]=x}
products+=cost;rounds.push({m,n,parity,mode:kind,products:cost,live_words:h});}
q=Q}return {q,products,rounds}}

function fastPhase(F,U,f,k){const r=F.length-1;if(!r)return {phase:0,products:0,reciprocalProducts:0,evalProducts:0,d:0,qlen:0};const b=1<<k,qlen=Math.ceil(f.length/b),d=r*b;if(d>4095)throw Error("too long");
const {q,products:rp,rounds}=reciprocal(F,qlen),qb=q.map(x=>pow(x,b));
const D=Array.from({length:d},(_,i)=>{let a=0;for(let j=0;i+b*j<f.length;j++)a^=mul(f[i+b*j],qb[j]);return a});
const {xs,columns}=interpolation(d);let acc=0;for(let i=0;i<d;i++){let v=0;for(let j=0;j<d;j++)v^=mul(D[j],columns[i][j]);let z=evaluate(F,xs[i]),a=z;for(let j=1;j<k;j++)a=mul(mul(a,a),z);acc^=mul(mul(evaluate(U,xs[i]),a),v)}
return {phase:trace(acc),products:rp+d*(k+1),reciprocalProducts:rp,evalProducts:d*(k+1),d,qlen,rounds}}

function trim(a){while(a.length&&a[a.length-1]===0)a.pop();return a}

function add(a,b){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)^(b[i]||0)))}

function makeBaseline(){
 let count={mul:0,inv:0,square:0,publicLinear:0},stage="";const stages={};
 function bump(k){count[k]++;const s=stages[stage]??(stages[stage]={mul:0,inv:0,square:0,publicLinear:0});s[k]++}
 function mm(a,b){if(a&&b&&a!==1&&b!==1)bump("mul");return mul(a,b)}
 function inv(a){if(!a)throw Error("inverse");if(a!==1)bump("inv");return pow(a,-1)}
 function pm(a,b){if(!a.length||!b.length)return [];const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]^=mm(a[i],b[j]);return trim(c)}
 function div(a,b){if(!b.length)throw Error("div");a=a.slice();let q=Array(Math.max(0,a.length-b.length+1)).fill(0),iv=inv(b[b.length-1]);while(a.length>=b.length){let k=a.length-b.length,v=mm(a[a.length-1],iv);q[k]=v;for(let j=0;j<b.length;j++)a[k+j]^=mm(v,b[j]);trim(a)}return [trim(q),a]}
 function mod(a,b){return div(a,b)[1]}
 function exact(a,b){let [q,r]=div(a,b);if(r.length)throw Error("not exact");return q}
 function gcd(a,b){while(b.length){let r=mod(a,b);a=b;b=r}let z=inv(a[a.length-1]);return a.map(x=>mm(x,z))}
 function invmod(a,p){let r=p,t=a,u=[],v=[1];while(t.length){let [q,s]=div(r,t);[r,t]=[t,s];[u,v]=[v,add(u,pm(q,v))]}if(r.length!==1)throw Error("gcd");let z=inv(r[0]);return mod(u.map(x=>mm(x,z)),p)}
 function sq(a,p){if(!a.length)return [];let t=Array(2*a.length-1).fill(0);for(let i=0;i<a.length;i++){t[2*i]=mul(a[i],a[i]);bump("square")}return mod(t,p)}
 const U=Array.from({length:63},(_,i)=>E[65*i]),sub8=Array.from(new Set(U.map(u=>u^pow(u,8)))).sort((a,b)=>a-b);
 function split(P,z,t,values){let rest=P.slice(),zr=z.slice(),tr=t.slice(),out=[];for(const v of values.slice(0,-1)){if(rest.length===1)break;if(tr.length<=1){out.push([tr[0]||0,rest,zr]);return out}let g=gcd(rest,add(tr,[v]));if(g.length===1)continue;if(g.length===rest.length){out.push([v,rest,zr]);return out}out.push([v,g,mod(zr,g)]);rest=exact(rest,g);zr=mod(zr,rest);tr=mod(tr,rest)}if(rest.length>1)out.push([values.at(-1),rest,zr]);return out}
 function localMask(f,u){let p=Array(65).fill(0),v=1;for(let k=0;k<63;k++){for(let j=0;j<65;j++)p[j]^=mul(f[k*65+j]||0,v);v=mul(v,u)}return trim(p)}
 function reduceMask(f,P){const r=P.length-1;if(r>8)return mod(f,P);let powers=[[1],mod([0,1],P)];for(let i=2;i<=8;i++)powers.push(i%2?mod([0,...powers[i-1]],P):sq(powers[i/2],P));let out=[];for(let k=Math.ceil(f.length/8)-1;k>=0;k--){if(out.length)out=mod(pm(out,powers[8]),P);let block=[];for(let j=0;j<8&&k*8+j<f.length;j++){let t=f[k*8+j];block=add(block,powers[j].map(x=>{if(x&&t&&x!==1&&t!==1)bump("publicLinear");return mul(x,t)}))}out=add(out,block)}return out}
 function run(F,S,f){let P=F.slice().reverse(),r=P.length-1;if(!r)return {phase:0,count,stages};stage="norm";let z=mod([...Array(65).fill(0),1],P);let parts;if(z.length===1)parts=[[z[0],P]];else{stage="tower";let t=z.slice();for(let i=0;i<3;i++)t=sq(t,P);t=add(t,z);let bs=split(P,z,t,sub8);parts=[];for(let [v,a,b] of bs){let values=U.filter(u=>(u^pow(u,8))===v);if(b.length<=1)parts.push([b[0],a]);else for(let [u,pp] of split(a,b,b,values))parts.push([u,pp])}}let rows=[];stage="mask";for(const [u,p] of parts){rows.push([p,reduceMask(localMask(f,u),p)])}stage="CRT";while(rows.length>1){rows.sort((a,b)=>a[0].length-b[0].length);let [a,A]=rows.shift(),[b,B]=rows.shift();let t=mod(pm(mod(add(A,B),a),invmod(mod(b,a),a)),a);rows.push([pm(a,b),add(B,pm(b,t))])}let acc=0;stage="phase";for(let j=0;j<rows[0][1].length;j++)acc^=mm(rows[0][1][j],S[j]);return {phase:trace(acc),count,stages}}
 return run
}

function padF(F,r){let a=F.slice();for(let j=F.length-1;j<r;j++){let b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]^=a[i];b[i+1]^=a[i]}a=b}return a}

function rand(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0}

function sample(w,mode){const pool=Array.from({length:N},(_,i)=>i).filter(i=>mode%4===0||(mode%4===1?i%63===7:mode%4===2?[1,3,9].includes(i%63):i>=71));for(let i=0;i<w;i++){const j=i+rand()%(pool.length-i);[pool[i],pool[j]]=[pool[j],pool[i]]}const pos=pool.slice(0,w),amp=pos.map(()=>1+rand()%N);let cancelled=false;if(mode>=4&&w>=2){let s=0;for(let j=0;j<w-1;j++)s^=mul(amp[j],E[pos[j]]);if(s){amp[w-1]=mul(s,pow(E[pos[w-1]],-1));cancelled=true}}const S=Array.from({length:70},(_,i)=>{let s=0;for(let j=0;j<w;j++)s^=mul(amp[j],E[((i+1)*pos[j])%N]);return s});const f=Array.from({length:N},()=>rand()%M);let ex=0;for(let j=0;j<w;j++)ex^=mul(mul(amp[j],E[pos[j]]),evaluate(f,E[pos[j]]));return {S,f,phase:trace(ex),cancelled}}

function test(){
 let rows=[],errors=[],cancelled=0;for(let w=0;w<=35;w++)for(let mode=0;mode<8;mode++){
  const t=sample(w,mode),a=bm(t.S);cancelled+=t.cancelled;if(a.r!==w)throw Error("BM degree");
  const old=makeBaseline()(a.F,t.S,t.f),u=numerator(a.F,t.S),row={w,mode,bm:a.products,bmInv:a.inverses,old:old.count,numerator:u.products,variants:{}};
  if(old.phase!==t.phase)errors.push({w,mode,stage:"old"});
  for(let k of [2,3,4]){let v=fastPhase(a.F,u.U,t.f,k);if(v.phase!==t.phase)errors.push({w,mode,k});row.variants[k]={products:v.products,reciprocal:v.reciprocalProducts,evaluation:v.evalProducts,points:v.d,q:v.qlen}}
  const p=padF(a.F,35),nu=numerator(p,t.S),z=fastPhase(p,nu.U,t.f,3);
  if(z.phase!==t.phase)errors.push({w,mode,stage:"padded"});row.fixed35={products:z.products+nu.products,reciprocal:z.reciprocalProducts,evaluation:z.evalProducts,numerator:nu.products,points:z.d,q:z.qlen};rows.push(row)
 }
 const mean=(rr,fn)=>rr.reduce((a,r)=>a+fn(r),0)/rr.length;
 const summarize=rr=>({cases:rr.length,old:{phaseNontrivialMul:mean(rr,r=>r.old.mul),phaseInv:mean(rr,r=>r.old.inv),publicLinear:mean(rr,r=>r.old.publicLinear),bmNontrivialMul:mean(rr,r=>r.bm),totalNontrivialMul:mean(rr,r=>r.old.mul+r.bm)},new:Object.fromEntries([2,3,4].map(k=>[k,{phaseScheduledProducts:mean(rr,r=>r.variants[k].products+r.numerator),reciprocal:mean(rr,r=>r.variants[k].reciprocal),evaluation:mean(rr,r=>r.variants[k].evaluation),totalMixedCounting:mean(rr,r=>r.variants[k].products+r.numerator+r.bm),maxPhaseProducts:Math.max(...rr.map(r=>r.variants[k].products+r.numerator))}])),fixed35:rr[0].fixed35});
 return {scope:"Independent CPU only: raw weighted S1..S70 and arbitrary public polynomial, no supplied roots or amplitudes, no physical KMB; old counts observed nontrivial mul/inv, new counts scheduled variable product slots incl final full field product; public transforms excluded; no official samples",cases:rows.length,cancelled,errors,all:summarize(rows),dense:summarize(rows.filter(r=>r.w>=30)),w35:summarize(rows.filter(r=>r.w===35)),rows};
}
console.log(JSON.stringify(test(),null,2));
