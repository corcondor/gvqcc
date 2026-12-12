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
assert.equal(createHash("sha256").update(raw).digest("hex"),"0c15b642020cc378b8af79d10605028a8e52d1e2c6d1530275a7b1a5d02f2718");
const data=JSON.parse(readFileSync(new URL("witness.json",import.meta.url),"utf8"));
assert.equal(data.length,768);
assert.equal(new Set(data.map(r=>r[1])).size,768);
const wires=[12,20,26,35,31,1,16,27,34,21,18],xs=data.map(r=>r[0]);
assert.equal(new Set(xs).size,768);
assert(xs.every(x=>Number.isInteger(x)&&x>=1&&x<=3133452));
const obs=sample(decode(raw.toString("base64")),xs,[21480,21725]);
for(const [k,t] of [21480,21725].entries()){
  for(let i=0;i<xs.length;i++){
    const value=wires.reduce((v,q,j)=>v|(Number(obs[t][q]>>BigInt(i)&1n)<<j),0);
    assert.equal(value,data[i][k+1]);
  }
}
const one=(1n<<BigInt(xs.length))-1n;
function pack(k){return [one,...wires.map((_,j)=>BigInt("0b"+data.slice().reverse().map(r=>r[k]>>j&1).join("")))];}
function basis(){const b=new Map();
  const pivot=v=>{const h=v.toString(16);return (h.length-1)*4+Math.floor(Math.log2(parseInt(h[0],16)));};
  const rem=v=>{let t=0n;while(v){const p=pivot(v),a=b.get(p);if(a)v^=a;else{const q=1n<<BigInt(p);t^=q;v^=q;}}return t;};
  return {rem,add:v=>{v=rem(v);if(!v)return false;b.set(pivot(v),v);return true;},size:()=>b.size};
}
const X=pack(1),Y=pack(2),B=X.slice(0,11);
assert.equal(X[11],one^X[5]);
for(const [a,b,c] of eqs){
  const f=ids=>ids.reduce((p,i)=>p^B[i],0n);
  B.push((f(a)&f(b))^f(c));
}
for(const [j,y] of [3,4,7,null,9,null,10,null,11,6,8].entries())if(y!==null)assert.equal(Y[y],B[11+j]);
assert.equal(B[21],B[8]^B[6]^(B[6]&B[20]));
const after=B.slice();after[2]=one^B[1]^B[2];after[5]=one^B[1]^B[5];
// At each stated erasure, check that its target is a quadratic of remaining coordinates.
let live=Array.from({length:20},(_,j)=>j+1);
function erase(q){
  live=live.filter(j=>q!==j);const b=basis();b.add(one);
  for(const i of live)b.add(after[i]);
  for(const i of live)for(const j of live)if(i<j)b.add(after[i]&after[j]);
  assert.equal(b.rem(after[q]),0n);
}
erase(10);live.push(21);
for(const i of [1,3,8,9])erase(i);
const debts=[4,6,7,14,16,18],z=basis();
assert.deepEqual(live.filter(x=>!debts.includes(x)).map(i=>after[i]).reduce((arr,v)=>{if(z.add(v))arr.push(v);return arr;},[]).length,10);
const yBase=basis();const y=Y.filter(v=>yBase.add(v));
for(const i of live)if(!debts.includes(i))assert.equal(yBase.rem(after[i]),0n);
const ph=Array.from({length:64},(_,i)=>debts.reduce((a,d,j)=>i>>j&1?a^B[d]:a,0n));
const stats=[],D=basis(),degrees=Array(64).fill(null);
function visit(start,left,v){if(!left){D.add(v);return;}for(let i=start;i<=y.length-left;i++)visit(i+1,left-1,v&y[i]);}
for(let k=0;k<=10;k++){
  visit(1,k,one);
  stats.push([k,D.size(),ph.filter(v=>!D.rem(v)).length]);
  ph.forEach((v,j)=>{if(degrees[j]===null&&!D.rem(v))degrees[j]=k;});
}
const sum=degrees.map(k=>Math.max(0,k-2)).reduce((a,b)=>a+b);
assert.equal(sum,399);
console.log(JSON.stringify({stats,minimum_expected_terminal_cleanup:sum/64},null,2));
