// SPDX-License-Identifier: Apache-2.0
// Original InvSqrt circuit builder: Syed Asad Ali; see ../NOTICE.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const decode=(str)=>{let alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";str=str.replace(/\s/g,"");let bytes=new Uint8Array(str.length*3/4), n=0,acc=0,k=0; for(const c of str){let j=alphabet.indexOf(c);if(j<0)break;acc=(acc<<6)|j;k+=6;if(k>=8){k-=8;bytes[n++]=acc>>k&255;}}let v=new DataView(bytes.buffer,0,n), p=104; const pkt=()=>{let l=v.getUint32(p+8,true);p+=16;let b=new DataView(bytes.buffer,p,l);p+=l;return b;};for(let i=0;i<v.getUint32(28,true);i++)pkt();let s=[null],ptr=Array(12).fill(0);for(let i=1;i<=11;i++)s.push(pkt());const get=i=>s[i].getUint32((ptr[i]++)*4,true);let rows=[];for(let i=0;i<s[1].byteLength;i++){let o=s[1].getUint8(i);let a=[[],[7],[5,6],[2,3,4]][o>>4&3].map(get); rows.push([o,a,o&64?get(8):null,o&128?get(9):null]);}return rows};
const sample=(r,xs,from,to,before)=>{const N=BigInt(xs.length),one=(1n<<N)-1n, st=[true],b=new Map();let f=null;
const q=Array.from({length:36},(_,i)=>i>=22?0n:BigInt("0b"+xs.slice().reverse().map(x=>x>>i&1).join("")));
let basis=[one];const add=v=>{let z=v;for(let p of basis)if((z^p)<z)z^=p;if(z)basis.push(z);};
for(let i=0;i<=to;i++){if(i===before)f=q[23];if(i>=from)for(const v of q)add(v);if(i===to)break;const [o,w,k,j]=r[i],op=o&127,on=st.at(-1)&&(j===null||b.get(j));if(op===1){if(j===null)st.pop();else st.push(on);}else if(on){
if(op===80){q[w[0]]=0n;b.set(k,0);}
else if(op===66)b.set(k,1^(b.get(k)??0));
else if(op===64||op===65)b.set(k,op-64);
else if([17,33,49].includes(op)){let z=one;for(const p of w.slice(0,-1))z&=q[p];q[w.at(-1)]^=z}
else if([34,50].includes(op)){let [x,y]=w.slice(-2),d=(q[x]^q[y])&(op===34?one:q[w[0]]);q[x]^=d;q[y]^=d}
else if(![0,16,19,32,48].includes(op))throw Error(op+" "+i);}}return {f,basis}};
const base=readFileSync(process.argv[2]);
const joint=readFileSync(process.argv[3]);
const xs=JSON.parse(readFileSync(process.argv[4],"utf8"));
const u=readFileSync(new URL("weights.txt",import.meta.url),"utf8").trim().split("").map(Number);
assert.equal(xs.length,1080);
assert.equal(new Set(xs).size,1080);
assert(xs.every(x=>Number.isInteger(x)&&x>=1&&x<=3133452));
assert.equal(u.length,1080);
const pins=[
  ["combined36",base,"8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df",16045,16063],
  ["joint14",joint,"51585df1968c3f706b4731dbd702b230e3eb3d5dab9652f50090d57529a6685d",13455,13473],
];
const results=[];
let pre=null;
for(const [name,bytes,sha,cut,from] of pins){
  assert.equal(createHash("sha256").update(bytes).digest("hex"),sha);
  const rows=decode(bytes.toString("base64"));
  assert.deepEqual(rows[cut],[80,[23],1403,null]);
  const to=from+253,{f,basis}=sample(rows,xs,from,to,cut);
  assert.equal(basis.length,17);
  if(pre){ assert.equal(f,pre.f); assert.deepEqual(basis,pre.basis); }
  pre={f,basis};
  const dot=v=>{let s=0,i=0;while(v){if(v&1n)s+=u[i];v>>=1n;i++;}return s%8;};
  const counts=[0,0,0,0,0],weights=[1,1,1,2,4];
  function walk(start,left,v,k){
    if(!left){ assert.equal(dot(v)*weights[k]%8,0);counts[k]++;return; }
    for(let i=start;i<=basis.length-left;i++)walk(i+1,left-1,v&basis[i],k);
  }
  for(let k=0;k<=4;k++)walk(1,k,basis[0],k);
  assert.deepEqual(counts,[1,16,120,560,1820]);
  assert.equal(dot(f)*4%8,4);
  assert.equal(f.toString(2).replaceAll("0","").length,33);
  results.push({name,sha,cut,from,to,zero_weighted_columns:2517,target_dot_mod8:4});
}
console.log(JSON.stringify(results,null,2));
