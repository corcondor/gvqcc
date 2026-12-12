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
// Traverse arithmetic cuts backwards. Reaching an earlier cut requires its
// original product factors, not just a cheap cleanup basis at the end.
function run(budget){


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



const ok=dfs(U,21,budget,[]);
return {ok,best,states:memo.size,hist,success,cuts};
}
const audits=[2,2.125,2.25,2.5].map(budget=>({budget,...run(budget)}));
assert.deepEqual(audits.map(a=>a.ok),[false,false,false,true]); 
assert.deepEqual(audits.map(a=>a.states),[30,30,48,83]);
const obstruction=audits[2].cuts[19][0];
function localLoans(){

const s=obstruction.s, target=v(19), H=s.filter(c=>c!==target);
const h=qspace(H), r=h.Q.rem(val(target),true);
const L=mat();for(const a of H)L.add(BigInt(a));const C=[];
for(let i=0;i<19;i++)if(L.add(BigInt(v(i))))C.push(v(i));
const Ax=[0];for(const a of C)Ax.push(...Ax.map(b=>b^a));

const result=[];
for(let dimension=0;dimension<=3;dimension++){
 let tried=0, passing=0, first=null, formula=null, qualifying=[];
 function walk(chosen,axes){
  if(chosen.length===dimension){
   tried++;
   const K=[...H,...chosen], Q=qspace(K);
   if(Q.Q.solve(val(target))===null)return;
   passing++;qualifying.push(chosen);
   if(!first)first=chosen;
   if(!formula)for(const a of [67427,...K.slice(1)]){ const LM=mat();for(const k of K)LM.add(BigInt(k));if(LM.rem(BigInt(a)))continue;
    const Z=mat();
    for(const p of K)Z.add(val(p),BigInt(p)<<22n);
    for(const p of K)Z.add(val(p)&val(a),BigInt(p));
    const m=Z.solve(val(target));
    if(m!==null){formula={borrow:chosen,a,b:Number(m&((1n<<22n)-1n)),c:Number(m>>22n)};break;}
   }return;
  }
  for(const a of Ax.slice(1)){
   if(a<=(chosen.at(-1)??0)||axes.some(b=>(a^b)<a))continue;
   walk([...chosen,a],axes.concat(axes.map(b=>a^b)));
  }
 }
 walk([], [0]);
 result.push({dimension,tried,passing,qualifying,formula});
}
return {basis:H,quotient:C,result};

}
function untouchedLoans(){

const sidePacked=sidePacked0;
const Lvec=[1,4,32,2048,4096,8192,32768,131072,10,80,256,328192,16].map(val).concat(sidePacked.map(([i,h])=>BigInt("0x"+h))), C=[2,128,512,1024,16384,65536];
const target=B[19], LQ=mat();
for(let i=0;i<Lvec.length;i++)for(let j=i;j<Lvec.length;j++)LQ.add(Lvec[i]&Lvec[j]);
let axes=[0];for(const c of C)axes=axes.concat(axes.map(a=>a^c));
const projected=axes.map(a=>Lvec.map(h=>LQ.rem(h&val(a),true)));
const targetReduced=LQ.rem(target,true), results=[];
for(let dim=0;dim<=2;dim++){
 let tried=0,passing=0;
 function solve(inds){
  tried++;
  const p=mat();for(const i of inds)for(const a of projected[i])p.add(a);
  if(inds.length===2)p.add(LQ.rem(val(axes[inds[0]])&val(axes[inds[1]]),true));
  if(!p.rem(targetReduced))passing++;
 }
 if(!dim)solve([]);
 if(dim===1)for(let i=1;i<axes.length;i++)solve([i]);
 if(dim===2)for(let i=1;i<axes.length;i++)for(let j=i+1;j<axes.length;j++)if(j<(i^j))solve([i,j]);
 results.push({dim,tried,passing});
}
return {wires:sidePacked.map(p=>p[0]),results};
}
const local=localLoans(), side=untouchedLoans();
assert.deepEqual(local.result.map(r=>[r.tried,r.passing]),[[1,0],[63,0],[651,0],[1395,2]]);
assert.deepEqual(side.results.map(r=>r.passing),[0,0,0]);
const f=local.result[3].formula;
assert.equal((val(f.a)&val(f.b))^val(f.c),B[19]);

function collisionAudit(){
const H0=local.basis.map(val), S0=sidePacked0.map(([i,h])=>BigInt("0x"+h));
const Xs=[...H0,...S0], goal=[19,20,21];
const seen=new Map(), witness={};let collision=0;
for(let j=0;j<data.length;j++){
 const row=BigInt(j);
 const bits=Xs.map(a=>Number(a>>row&1n)).join("");
 const old=seen.get(bits);
 if(old===undefined){seen.set(bits,j);continue;}
 collision++;
 for(const i of goal)if(!witness[i]&&((B[i]>>row^B[i]>>BigInt(old))&1n))
  witness[i]={x:[data[old][0],data[j][0]],word:[data[old][1],data[j][1]],value:[Number(B[i]>>BigInt(old)&1n),Number(B[i]>>row&1n)],same_signature:bits};
}
return {ranked_rows:seen.size,collisions:collision,witness};
}
function informationAudit(){
const coords=local.basis, quo=local.quotient, side=sidePacked0.map(([i,h])=>BigInt("0x"+h));
const cols=coords.map(val).concat(side);
const valmask=(columns,j)=>columns.reduce((a,b,i)=>a+(Number(b>>BigInt(j)&1n)*2**i),0);
const compress=new Map();
for(let i=0;i<data.length;i++){const k=valmask(cols,i); if(!compress.has(k))compress.set(k,[]);compress.get(k).push([valmask(quo.map(val),i),valmask([B[19],B[20],B[21]],i)]);}
const ds=[new Set(),new Set(),new Set(),new Set()];
for(const c of compress.values())for(const [u,v] of c)for(const [x,y] of c){
  for(let j=0;j<3;j++)if((v^y)>>j&1)ds[j].add(u^x);
  if(v!==y)ds[3].add(u^x);
}
const dot=(a,b)=>{let x=a&b,v=0;while(x){v^=1;x&=x-1;}return v;};
const info=[];
for(let d=0;d<=3;d++){
 const pass=[0,0,0,0],first=[null,null,null,null];
 function gen(g,S){
  if(g.length===d){ds.forEach((D,i)=>{if([...D].every(z=>g.some(a=>dot(a,z)))){pass[i]++;first[i]??=g.map(a=>quo.reduce((m,q,i)=>m^(a>>i&1?q:0),0));}});return;}
  for(let a=(g.at(-1)??0)+1;a<64;a++)if(!S.some(b=>(a^b)<a))gen([...g,a],S.concat(S.map(b=>a^b)));
 }gen([],[0]);info.push({dimension:d,pass,first});
}
return {distinct_forbidden_differences:ds.map(x=>x.size), info};
}

const collisions=collisionAudit(), information=informationAudit();
assert.deepEqual(collisions.witness[19].x,[263,391]);
assert.deepEqual(collisions.witness[20].x,[431,559]);
assert.deepEqual(information.info[1].pass,[1,1,1,1]);
assert.deepEqual(information.info[1].first,[[2],[2],[2],[2]]);
const P=local.basis.map(val).concat(B[1],sidePacked0.map(([i,h])=>BigInt("0x"+h)));
const quadratic=mat();for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)quadratic.add(P[i]&P[j]);
const quotientRank=mat();const rank=[B[20],B[21]].map(x=>quotientRank.add(quadratic.rem(x,true))).filter(Boolean).length;
assert.equal(rank,2);
const D=B[6]^B[9]^B[15]^B[16]^B[17]^B[18];
const first=(B[8]&D)^D, output=B[8]^(first&(B[1]^B[5]));
assert.equal(output,B[21]);
console.log(JSON.stringify({cuts:cutsKMB,local_words:xs.length,audits,local,side,collisions,information,joint_B20_B21_rank_mod_quadratics:rank},null,2));
