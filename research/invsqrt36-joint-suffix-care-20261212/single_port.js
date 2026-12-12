// node single_port.js path36.kmb
const fs=require('fs');
function parse(s){const cs="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";let a=[],v=0,n=0;for(let c of s){let k=cs.indexOf(c);if(k<0)continue;v=v<<6|k;n+=6;if(n>=8){n-=8;a.push(v>>n&255)}}const data=Uint8Array.from(a),d=new DataView(data.buffer),sec={};for(let i=104;i<data.length;){let k=Number(d.getBigUint64(i,true)),n=Number(d.getBigUint64(i+8,true));sec[k]=data.slice(i+16,i+16+n);i+=16+n}const ns=Array(10).fill(0),views=Object.fromEntries(Object.entries(sec).map(([k,v])=>[k,new DataView(v.buffer)])),take=k=>views[k].getUint32(ns[k]++*4,true),cols=[[],[7],[5,6],[2,3,4]];return Array.from(sec[1],(raw,i)=>({i,k:raw&127,w:cols[(raw>>4)&3].map(take),m:raw&64?take(8):null,c:raw&128?take(9):null}))}
function audit(ops){
 const N=3133452,ALL=(1n<<BigInt(N+1))-2n,D=Math.ceil((N+1)/4),initial=Array.from({length:36},(_,i)=>{if(i>=22)return 0n;let p=i===0?"a":i===1?"c":"f".repeat(2**(i-2))+"0".repeat(2**(i-2));return BigInt("0x"+p.repeat(Math.ceil(D/p.length)).slice(-D))&ALL});
 const a=19601,b=19625,e=20235;
 function step(o,q,c,stack,force){let g=stack.at(-1);if(o.c!==null)g&=(o.c>>>31?ALL:0n)^c[o.c&0x7fffffff];let w=o.w;if(force!==undefined){q[w.at(-1)]^=force&g;return}if(o.k===1){if(o.c===null)stack.pop();else stack.push(g)}else if(o.k===66)c[o.m]^=g;else if(o.k===80){q[w[0]]&=ALL^g;c[o.m]&=ALL^g}else if([17,33,49].includes(o.k)){let v=g;for(let j of w.slice(0,-1))v&=q[j];q[w.at(-1)]^=v}else if(o.k===34||o.k===50){let a=w.at(-2),b=w.at(-1),v=(q[a]^q[b])&g;if(o.k===50)v&=q[w[0]];q[a]^=v;q[b]^=v}}
 let q=initial.slice(),c=Array(2146).fill(0n),stack=[ALL],st;
 for(let o of ops){if(o.i===a)st=[q.slice(),c.slice(),stack.slice()];if(o.i===e)break;step(o,q,c,stack)}
 const target=q.slice();
 function go(st,lo,hi,first,v1,second,v2){let [q,c,s]=st.map(x=>x.slice());for(let j=lo;j<hi;j++)step(ops[j],q,c,s,j===first?v1:j===second?v2:undefined);return [q,c,s]}
 function equal(a,b){let v=0n;for(let i=0;i<36;i++)v|=a[i]^b[i];return ALL^v}

 let A=go(st,a,e,a,0n)[0],B=go(st,a,e,a,ALL)[0];
 let care=0n;for(let i=0;i<36;i++)care|=A[i]^B[i];let targetUpdate=st[0][8]&st[0][9],f=ALL^st[0][8]^st[0][9];
 function pc(v){let lut=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4],n=0;for(let k of v.toString(16))n+=lut[parseInt(k,16)];return n}
 let basis=new Map();function red(v){while(v){let s=v.toString(16),k=(s.length-1)*4+Math.floor(Math.log2(parseInt(s[0],16)));let z=basis.get(k);if(z===undefined)return [v,k];v^=z}return [0n,-1]}
 for(let v of [ALL,...st[0].filter((_,i)=>i!==14)]){let [z,k]=red(v&care);if(z)basis.set(k,z)}
 let err=care&(f^targetUpdate);return {a,e,N,care:pc(care),affine_rank:basis.size,augmented_rank:basis.size+(red(targetUpdate&care)[0]?1:0),candidate:'1 XOR q8 XOR q9',errors:pc(err),first_failed_x:err?(err&-err).toString(2).length-1:null}
}

const raw=fs.readFileSync(process.argv[2]);if(require('crypto').createHash('sha256').update(raw).digest('hex')!=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4')throw Error('SHA');console.log(JSON.stringify(audit(parse(raw.toString('base64'))),null,2));
