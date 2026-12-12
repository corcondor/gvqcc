// Node.js independent bit-parallel replay (only sign and data; not official angle verifier)
const fs=require('fs');
function parse(data){const d=new DataView(data.buffer,data.byteOffset,data.byteLength),sections=[];for(let p=104;p<data.length;){let k=Number(d.getBigUint64(p,true)),n=Number(d.getBigUint64(p+8,true));sections.push([k,data.slice(p+16,p+16+n)]);p+=16+n}const sec=Object.fromEntries(sections),n=Array(10).fill(0),views=Object.fromEntries(sections.map(([k,v])=>[k,new DataView(v.buffer)])),take=k=>views[k].getUint32(n[k]++*4,true),cols=[[],[7],[5,6],[2,3,4]],ops=Array.from(sec[1],(raw,i)=>({i,raw,k:raw&127,w:cols[(raw>>4)&3].map(take),m:raw&64?take(8):null,c:raw&128?take(9):null}));for(let i=2;i<=9;i++)if(n[i]*4!==sec[i].length)throw Error("column mismatch");return {sections,ops,cols}}
function validate(ops,child,offset){
 const N=3133452,ALL=(1n<<BigInt(N+1))-2n,D=Math.ceil((N+1)/4),initial=Array.from({length:36},(_,i)=>{if(i>=22)return 0n;let p=i===0?"a":i===1?"c":"f".repeat(2**(i-2))+"0".repeat(2**(i-2));return BigInt("0x"+p.repeat(Math.ceil(D/p.length)).slice(-D))&ALL});
 function pc(v){let s=v.toString(16),n=0;let lut=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];for(let k of s)n+=lut[parseInt(k,16)];return n}
 function first(v){return v?(v&-v).toString(2).length-1:null}
 function step(o,q,c,s,coins,sign){let g=s.at(-1);if(o.c!==null)g&=(o.c>>>31?ALL:0n)^c[o.c&0x7fffffff];let w=o.w;if(o.k===1){if(o.c===null)s.pop();else s.push(g)}else if(o.k===66)c[o.m]^=g;else if(o.k===80){let m=coins.has(o.m)?ALL:0n;sign^=g&q[w[0]]&m;q[w[0]]&=ALL^g;c[o.m]^=(c[o.m]^m)&g}else if([17,33,49].includes(o.k)){let v=g;for(let j of w.slice(0,-1))v&=q[j];q[w.at(-1)]^=v}else if(o.k===34||o.k===50){let a=w.at(-2),b=w.at(-1),v=(q[a]^q[b])&g;if(o.k===50)v&=q[w[0]];q[a]^=v;q[b]^=v}else if([0,16,32,48].includes(o.k)){let v=g;for(let j of w)v&=q[j];sign^=v}return sign}
 function diff(q,r){let x=0n;for(let i=0;i<36;i++)x|=q[i]^r[i];return {count:pc(x),first_x:first(x),affected_wires:q.map((x,i)=>x!==r[i]?i:null).filter(x=>x!==null)}}
 let out=[];for(let on of [[],[87],[88],[1987]]){let coins=new Set(on),q=initial.slice(),c=Array(2146).fill(0n),s=[ALL],sign=0n;for(let o of ops.slice(0,a))sign=step(o,q,c,s,coins,sign);
 let u=q.slice(),v=q.slice(),cu=c.slice(),cv=c.slice(),su=s.slice(),sv=s.slice(),pu=sign,pv=sign;for(let o of ops.slice(a,e))pu=step(o,u,cu,su,coins,pu);for(let o of child.slice(a,e+offset))pv=step(o,v,cv,sv,coins,pv);let exit=diff(u,v),phase=pu^pv;
 let exitPhase={count:pc(phase),first_x:first(phase)};
 for(let o of ops.slice(e))pu=step(o,u,cu,su,coins,pu);for(let o of child.slice(e+offset))pv=step(o,v,cv,sv,coins,pv);let final=diff(u,v),restoration=diff(v,initial);
 out.push({coins_one:on,exit,exitPhase,final,restoration,finalSignDifference:pc(pu^pv)})
 }
 return {inputs:N,histories:out}
}
const root=__dirname,up=root+'/../invsqrt36-conditional-arithmetic-20261212/';const parent=parse(new Uint8Array(fs.readFileSync(up+'path36.kmb'))).ops,child=parse(new Uint8Array(fs.readFileSync(root+'/REJECTED_1426.kmb'))).ops;const a=19601,b=19625,e=20235;console.log(JSON.stringify(validate(parent,child,child.length-parent.length),null,2));
