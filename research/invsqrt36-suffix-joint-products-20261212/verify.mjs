// SPDX-License-Identifier: Apache-2.0
// Original InvSqrt circuit builder: Syed Asad Ali (see NOTICE in pinned source).
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const decode=(str)=>{let alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";str=str.replace(/\s/g,"");let bytes=new Uint8Array(str.length*3/4), n=0,acc=0,k=0; for(const c of str){let j=alphabet.indexOf(c);if(j<0)break;acc=(acc<<6)|j;k+=6;if(k>=8){k-=8;bytes[n++]=acc>>k&255;}}let v=new DataView(bytes.buffer,0,n), p=104; const pkt=()=>{let l=v.getUint32(p+8,true);p+=16;let b=new DataView(bytes.buffer,p,l);p+=l;return b;};for(let i=0;i<v.getUint32(28,true);i++)pkt();let s=[null],ptr=Array(12).fill(0);for(let i=1;i<=11;i++)s.push(pkt());const get=i=>s[i].getUint32((ptr[i]++)*4,true);let rows=[];for(let i=0;i<s[1].byteLength;i++){let o=s[1].getUint8(i);let a=[[],[7],[5,6],[2,3,4]][o>>4&3].map(get); rows.push([o,a,o&64?get(8):null,o&128?get(9):null]);}return rows};
const sample=(rows,xs,pts)=>{const n=xs.length, one=(1n<<BigInt(n))-1n,b=new Map(),st=[true],out={}; const q=Array.from({length:36},(_,k)=>k>=22?0n:BigInt("0b"+xs.slice().reverse().map(x=>x>>k&1).join("")));
for(let i=0;i<=pts.at(-1);i++){if(pts.includes(i))out[i]=q.slice();if(i===pts.at(-1))break;const [o,w,k,j]=rows[i],op=o&127,on=st.at(-1)&&(j===null||b.get(j));if(op===1){if(j===null)st.pop();else st.push(on);}else if(on){
if(op===80){q[w[0]]=0n;b.set(k,0);}
else if(op===66)b.set(k,1^(b.get(k)??0));
else if(op===64||op===65)b.set(k,op-64);
else if([17,33,49].includes(op)){let z=one;for(const p of w.slice(0,-1))z&=q[p];q[w.at(-1)]^=z;}
else if([34,50].includes(op)){const [x,y]=w.slice(-2),d=(q[x]^q[y])&(op===34?one:q[w[0]]);q[x]^=d;q[y]^=d;}
else if(![0,16,19,32,48].includes(op))throw Error(op+" "+i);}}return out;};
const eqs=[[[1,2],[1,5],[0,3,5]],[[2,3],[2,5,11],[0,3,4,5,6,11]],[[4,6],[4,5,12],[4,6,7,8]],[[4,5],[4,7],[0,7]],[[4,5,7,8],[4,7,13],[0,6,9,14]],[[5,6,8],[9],[5,6,8]],[[5,6,8,9,14],[6,8,9,15],[5,8,9,10,15,16]],[[6],[17],[9,15,16,17]],[[5,6,8,9,10,16],[5,6,10,17],[0,5,6,8,9,15,16,18]],[[6,8,9,15,16,18],[8,19],[0,6,8]],[[6],[20],[6,8]]];

const raw=readFileSync(process.argv[2]);
assert.equal(createHash("sha256").update(raw).digest("hex"),
 "64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533");
const data=JSON.parse(readFileSync(new URL("../invsqrt36-triple-terminal-bound-20261212/witness.json",import.meta.url),"utf8"));
const rows=decode(raw.toString("base64")), xs=data.map(r=>r[0]), wires=[12,20,26,35,31,1,16,27,34,21,18];
const cutsKMB=[18961,19206], obs=sample(rows,xs,cutsKMB);
assert.equal(rows.length,19784);assert.equal(xs.length,768);
assert.equal(new Set(data.map(r=>r[1])).size,768);
assert.equal(new Set(xs).size,768);
assert(xs.every(x=>Number.isInteger(x)&&x>=1&&x<=3133452));
for(const [k,t] of cutsKMB.entries())for(let i=0;i<xs.length;i++){
  const n=wires.reduce((v,q,j)=>v|(Number(obs[t][q]>>BigInt(i)&1n)<<j),0);
  assert.equal(n,data[i][k+1]);
}
const inside=new Set(rows.slice(...cutsKMB).flatMap(r=>r[1]));
const sidePacked0=obs[cutsKMB[0]].flatMap((b,i)=>!inside.has(i)?[[i,b.toString(16)]]:[]);


const one=(1n<<BigInt(data.length))-1n;
const X=[one,...Array.from({length:11},(_,j)=>BigInt("0b"+data.slice().reverse().map(r=>r[1]>>j&1).join("")))];
const B=X.slice(0,11);
const xor=(v,ix)=>ix.reduce((s,i)=>s^v[i],0n);
for(const [a,b,c] of eqs) B.push((xor(B,a)&xor(B,b))^xor(B,c));
B[2]^=one^B[1]; B[5]^=one^B[1];
const G=[1,3,4,6,7,8,9,14,16,18], keep=[2,5,11,12,13,15,17,19,20,21];
const piv=v=>{const s=v.toString(16);return 4*(s.length-1)+Math.floor(Math.log2(parseInt(s[0],16)));};
function mat(){
 const b=Array(768);
 const rem=(v,full=false)=>{let r=0n;while(v){const p=piv(v),a=b[p];if(a)v^=a[0];else if(!full)return v;else {const d=1n<<BigInt(p);r|=d;v^=d;}}return r;};
 const solve=v=>{let m=0n;while(v){const a=b[piv(v)];if(!a)return null;v^=a[0];m^=a[1];}return m;};
 const add=(v,m=0n)=>{while(v){const p=piv(v),a=b[p];if(a){v^=a[0];m^=a[1];}else {b[p]=[v,m];return true;}}return false;};
 return {rem,solve,add};
}

const v=(i)=>1<<i, vget=(ids)=>ids.reduce((s,i)=>s^v(i),0);
const U=[0,...keep].map(v), T=[...U,...G.map(v)];
const val=c=>B.reduce((s,b,i)=>c&v(i)?s^b:s,0n);
function intersection(A, reduce){
 const r=mat(), out=[];
 for(const a of A){const z=reduce(val(a)), u=r.solve(z);if(u===null)r.add(z,BigInt(a));else out.push(a^Number(u));}
 return out;
}
function qspace(S){
 const Q=mat(), terms=[], P=S.map(val);
 for(let i=0;i<S.length;i++)for(let j=i;j<S.length;j++){
   Q.add(P[i]&P[j],1n<<BigInt(terms.length));terms.push([S[i],S[j]]);
 }
 return {Q,terms,P};
}

const Y=[one,...Array.from({length:11},(_,j)=>BigInt("0b"+data.slice().reverse().map(r=>r[2]>>j&1).join("")))];
const outSpace=mat();for(const a of U)outSpace.add(val(a));
assert(Y.every(y=>!outSpace.rem(y)));
const trace=mat();for(const x of B)assert(trace.add(x));

function jointClosure(){
const S0=Array.from({length:11},(_,i)=>v(i)), Y0=[11,12,13,15,17,19,20,21].map(v), aux=[14,16,18].map(v);
const side=sidePacked0.map(([i,h])=>BigInt("0x"+h));
function bset(vs){const M=mat();return vs.filter(s=>M.add(s));}
function vals(S){return S.map(val);}
function subspace(A,Z){
 const M=mat(),out=[];
 for(let i=0;i<A.length;i++){const r=Z.rem(A[i],true), f=M.solve(r);if(f===null)M.add(r,1n<<BigInt(i));else out.push(A[i]^A.reduce((s,a,j)=>f>>BigInt(j)&1n?s^a:s,0n));}
 return bset(out);
}
function spanQ(nums){const M=mat();for(let i=0;i<nums.length;i++)for(let j=i;j<nums.length;j++)M.add(nums[i]&nums[j]);return M;}
function clos(S,T){
 S=bset(S); T=bset(S.concat(T));const sizes=[S.length];
 while(true){const R=subspace(T,spanQ(S)); if(R.length===S.length)return {sizes,got:R.length,need:T.length}; S=R;sizes.push(R.length);}
}
const out={};const ax=[0];for(const a of aux)ax.push(...ax.map(u=>u^a));
for(const useSide of [false,true]){
 const init=vals(S0).concat(useSide?side:[]), rows=[];
 for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if(b<(a^b)){
   rows.push({aux:[a,b],...clos(init,vals(Y0.concat(ax[a],ax[b])))});
 }
 const tailS=bset(vals(Array.from({length:17},(_,i)=>v(i))).concat(useSide?side:[]));
 out[useSide?"side":"local"]={rows,tail:clos(tailS,vals([17,19,20,21].map(v)))};
}
return out;}
function tryRetiming(budget){


const TT=Array.from({length:22},(_,j)=>Array.from({length:j+1},(_,i)=>v(i)));
function cmask(ids){let a=vget(ids);if(a&v(2))a^=v(0)^v(1);if(a&v(5))a^=v(0)^v(1);return a;}

const memo=new Map(),hist={},cuts={};let best=Array(22).fill(0), success=null, cheap=[];
function independent(S,A){const M=mat();for(const a of S)M.add(BigInt(a));return A.filter(a=>M.add(BigInt(a)));}
function span(S, deg, pre){
 const P=S.map(val), D=mat();
 function rec(i,left,a){if(!left){D.add(a);return;}for(let j=i;j<=P.length-left;j++)rec(j+1,left-1,a&P[j]);}
 for(let d=0;d<=deg;d++)rec(1,d,one);
 return intersection(TT[pre],a=>D.rem(a,true));
}
function free(S,pre){
 for(;;){
  const add=independent(S,span(S,2,pre));
  if(!add.length)return S;
  S=[...S,...add];
 }
}
function dfs(S,pre,remaining,path){
 S=free(S,pre);
 if(S.length>best[pre])best[pre]=S.length;
 if(pre===10&&S.length===11){success=path;return true;}
 const M=mat();for(const a of S)M.add(BigInt(a));
 const key=pre+":"+TT[pre].map(a=>M.rem(BigInt(a),true).toString(36)).join(",");
 if((memo.get(key)??-1)>=remaining)return false;
 memo.set(key,remaining);if(pre===19||pre===20)(cuts[pre]??=[]).push({s:S,remaining,need:eqs[pre-11].map(cmask),miss:eqs[pre-11].map(cmask).map(a=>Number(M.rem(BigInt(a),true)))});
 const k=pre+":"+S.length+":"+remaining;hist[k]=(hist[k]??0)+1;

 if(pre>10){
   const e=S.find(a=>a&v(pre));
   const sub=S.filter(a=>a!==e).map(a=>a&v(pre)?a^e:a);
   const H=mat();for(const a of sub)H.add(BigInt(a));
   const suboptions=[];
   if(!e)suboptions.push(sub);
   if(e&&eqs[pre-11].map(cmask).every(a=>!H.rem(BigInt(a))))suboptions.push(sub);
   if(pre===21&&e&&[v(8),v(20)].every(a=>!H.rem(BigInt(a))))suboptions.push(sub);
   if(pre===21&&e&&!H.rem(BigInt(v(6)))&&!H.rem(BigInt(v(20)))&&H.rem(BigInt(v(8))))suboptions.push([...sub,v(8)]);
   for(const next of suboptions)if(dfs(next,pre-1,remaining,[...path,{cross:pre,axes:next}]))return true;
 }

 const costs=new Map();
 for(let d=1;d<=Math.floor(remaining*2);d++){
   const adds=independent(S,span(S,d+2,pre)).map(a=>Number(M.rem(BigInt(a),true)));
   let pool=[0];for(const a of adds)pool=pool.concat(pool.map(b=>a^b));
   for(const a of pool.slice(1))if(!costs.has(a))costs.set(a,d);
 }

 function groups(gens,spanCodes,sum){
   const last=gens.at(-1)??0;
   for(const a of costs.keys()){
     if(a<=last||spanCodes.some(b=>(a^b)<a))continue;
     const coset=spanCodes.map(b=>a^b);
     if(coset.some(b=>!costs.has(b)))continue;
     const s=sum+coset.reduce((n,b)=>n+costs.get(b),0), ns=spanCodes.concat(coset);
     const c=s/ns.length;
     if(c>remaining)continue;
     const G=[...gens,a];
     if(dfs([...S,...G],pre,remaining-c,[...path,{G,cost:c,pre}]))return true;
     if(groups(G,ns,s))return true;
   }
   return false;
 }
 return groups([],[0],0);
}



const ok=dfs(U,21,budget,[]); return {ok,best,states:memo.size,hist,success,cuts};
}
function scanAffineFactors(){
const H=[1,4,32,2048,4096,8192,32768,131072,10,80,256,328192,16].filter(x=>x!==328192), P=B.slice(0,18), n=P.length;
const Q=qspace(H).Q;
const rr=Q.rem(B[19],true), co=mat();let rank=0;
function coord(x){
 let r=co.solve(x);
 if(r===null){r=1n<<BigInt(rank++);co.add(x,r);}
 return r;
}
const cols=P.map(a=>P.map(b=>coord(Q.rem(a&b,true))));
const tr=co.solve(rr), row=Array(n).fill(0n);
const flags=[];
for(let i=1;i<2**n;i++){
 const bit=Math.clz32(i&-i)^31;
 for(let j=0;j<n;j++)row[j]^=cols[bit][j];
 let z=tr;const p=new Map();
 for(let r of row){
   while(r){
     const k=r&-r;
     if(!p.has(k)){p.set(k,r);break;}
     r^=p.get(k);
   }
 }
 while(z){const k=z&-z;if(!p.has(k))break;z^=p.get(k);}
 if(!z)flags.push(i^(i>>1));
}
return {n,rank,targetNonzero:rr!==0n,considered:2**n-1,count:flags.length,firstMasks:flags.slice(0,40)};
}
function scanB19WithSide(){
const H=[1], Side=sidePacked0.map(([i,h])=>BigInt('0x'+h)), D=mat(), P=B.slice(0,18).concat(Side).filter(g=>D.add(g)), n=P.length-1;
const Q=qspace(H).Q;for(const g of P)Q.add(g);
const rr=Q.rem(B[19],true), co=mat();let rank=0;
function coord(x){
 let r=co.solve(x);
 if(r===null){r=1n<<BigInt(rank++);co.add(x,r);}
 return r;
}
const cols=P.slice(1).map(a=>P.slice(1).map(b=>coord(Q.rem(a&b,true))));
const tr=co.solve(rr), row=Array(n).fill(0n);
const flags=[];
for(let i=1;i<2**n;i++){
 const bit=Math.clz32(i&-i)^31;
 for(let j=0;j<n;j++)row[j]^=cols[bit][j];
 let z=tr;const p=new Map();
 for(let r of row){
   while(r){
     const k=r&-r;
     if(!p.has(k)){p.set(k,r);break;}
     r^=p.get(k);
   }
 }
 while(z){const k=z&-z;if(!p.has(k))break;z^=p.get(k);}
 if(!z)flags.push(i^(i>>1));
}
return {n,rank,targetNonzero:rr!==0n,considered:2**n-1,count:flags.length,firstMasks:flags.slice(0,12)};
}
const closure=jointClosure(), alt=tryRetiming(2.25), helper=scanAffineFactors();
assert.deepEqual([closure.local.tail.got,closure.local.tail.need,closure.side.tail.got,closure.side.tail.need],[19,21,22,24]);
assert(closure.local.rows.every(r=>r.got<r.need));
assert(closure.side.rows.every(r=>r.got<r.need));
assert.equal(B[21], (B[8]&B[20])^B[20]^one);
assert.equal(B[21]^B[8]^B[6]^(B[6]&B[20]),0n);
assert.equal(alt.states,68);
assert.equal(alt.ok,false);
assert.equal(helper.considered,262143);
assert.equal(helper.count,0);
const priorAndSide=scanB19WithSide();
assert.equal(priorAndSide.considered,1048575);
assert.equal(priorAndSide.count,0);
function blockingWitnesses(){
const S0=Array.from({length:11},(_,i)=>v(i)), Y0=[11,12,13,15,17,19,20,21].map(v), aux=[14,16,18].map(v);
const side=sidePacked0.map(([i,h])=>BigInt("0x"+h));
function bset(vs){const M=mat();return vs.filter(s=>M.add(s));}
function vals(S){return S.map(val);}
function subspace(A,Z){
 const M=mat(),out=[];
 for(let i=0;i<A.length;i++){const r=Z.rem(A[i],true), f=M.solve(r);if(f===null)M.add(r,1n<<BigInt(i));else out.push(A[i]^A.reduce((s,a,j)=>f>>BigInt(j)&1n?s^a:s,0n));}
 return bset(out);
}
function spanQ(nums){const M=mat();for(let i=0;i<nums.length;i++)for(let j=i;j<nums.length;j++)M.add(nums[i]&nums[j]);return M;}
function clos(S,T){
 S=bset(S); T=bset(S.concat(T));const sizes=[S.length];
 while(true){const R=subspace(T,spanQ(S)); if(R.length===S.length)return {sizes,got:R.length,need:T.length}; S=R;sizes.push(R.length);}
}

const init=bset(vals(S0).concat(side)), T1=bset(init.concat(vals(Y0),B[14],B[16]));
let S=init;
for(;;){const next=subspace(T1,spanQ(S));if(next.length===S.length)break;S=next;}
const Q0=bset(S.flatMap((a,i)=>S.slice(i).map(b=>a&b)));
function prove(t,u){
 const sys=mat(), y=1n<<BigInt(Q0.length);let answer=null;
 for(let j=0;j<data.length;j++){
  const b=BigInt(j);let m=((t>>b&1n)?y:0n)|((u>>b&1n)?y<<1n:0n);
  for(let k=0;k<Q0.length;k++)if(Q0[k]>>b&1n)m|=1n<<BigInt(k);
  sys.add(m,1n<<b);answer=sys.solve(y);if(answer!==null)break;
 }
 if(answer===null)return null;
 const parity=x=>{let z=x&answer,p=0;while(z){z&=z-1n;p^=1;}return p;};
 if(Q0.some(parity)||!parity(t)||parity(u))throw Error("not dual");
 return data.flatMap((r,j)=>answer>>BigInt(j)&1n?[r[0]]:[]);
}
const dual=[prove(B[20],B[21]),prove(B[21],B[20])];
return {sRank:S.length,qRank:Q0.length,weight:dual.map(x=>x?.length??0),witness:dual};
}
const dual=blockingWitnesses();
assert.deepEqual(dual.weight,[40,22]);
console.log(JSON.stringify({cuts:cutsKMB,words:xs.length,closure,alt,helper,priorAndSide,dual},null,2));
