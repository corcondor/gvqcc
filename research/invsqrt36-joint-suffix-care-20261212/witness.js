// node witness.js path36.kmb
const fs=require('fs');
function parse(s){const cs="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";let a=[],v=0,n=0;for(let c of s){let k=cs.indexOf(c);if(k<0)continue;v=v<<6|k;n+=6;if(n>=8){n-=8;a.push(v>>n&255)}}const data=Uint8Array.from(a),d=new DataView(data.buffer),sec={};for(let i=104;i<data.length;){let k=Number(d.getBigUint64(i,true)),n=Number(d.getBigUint64(i+8,true));sec[k]=data.slice(i+16,i+16+n);i+=16+n}const ns=Array(10).fill(0),views=Object.fromEntries(Object.entries(sec).map(([k,v])=>[k,new DataView(v.buffer)])),take=k=>views[k].getUint32(ns[k]++*4,true),cols=[[],[7],[5,6],[2,3,4]];return Array.from(sec[1],(raw,i)=>({i,k:raw&127,w:cols[(raw>>4)&3].map(take),m:raw&64?take(8):null,c:raw&128?take(9):null}))}
function witness(ops){
const N=3133452,ALL=(1n<<BigInt(N+1))-2n,D=Math.ceil((N+1)/4),initial=Array.from({length:36},(_,i)=>{if(i>=22)return 0n;let p=i===0?"a":i===1?"c":"f".repeat(2**(i-2))+"0".repeat(2**(i-2));return BigInt("0x"+p.repeat(Math.ceil(D/p.length)).slice(-D))&ALL});
const a=19601,b=19625,e=20235;
function step(o,q,c,s,f){let g=s.at(-1);if(o.c!==null)g&=(o.c>>>31?ALL:0n)^c[o.c&0x7fffffff];let w=o.w;if(f!==undefined){q[w.at(-1)]^=f&g;return}if(o.k===1){if(o.c===null)s.pop();else s.push(g)}else if(o.k===66)c[o.m]^=g;else if(o.k===80){q[w[0]]&=ALL^g;c[o.m]&=ALL^g}else if([17,33,49].includes(o.k)){let v=g;for(let j of w.slice(0,-1))v&=q[j];q[w.at(-1)]^=v}else if(o.k===34||o.k===50){let a=w.at(-2),b=w.at(-1),v=(q[a]^q[b])&g;if(o.k===50)v&=q[w[0]];q[a]^=v;q[b]^=v}}
let q=initial.slice(),c=Array(2146).fill(0n),s=[ALL],st;
for(let o of ops){if(o.i===a)st=[q.slice(),c.slice(),s.slice()];if(o.i===e)break;step(o,q,c,s)}
const target=q.slice();function go(f,g){let [q,c,s]=st.map(x=>x.slice());for(let j=a;j<e;j++)step(ops[j],q,c,s,j===a?f:j===b?g:undefined);return q}function eq(v){let t=0n;for(let i=0;i<36;i++)t|=v[i]^target[i];return ALL^t}
let y=[eq(go(0n,0n)),eq(go(0n,ALL)),eq(go(ALL,0n)),eq(go(ALL,ALL))],care=(y[0]^y[1])&(y[2]^y[3]),need=ALL^y[0],h=y[0]^y[2];if((h&care)!==care)throw Error("slope");
let masks=[...st[0],need,care].map(v=>v.toString(16));function bit(s,x){let j=s.length-1-(x>>2);return j<0?0:(parseInt(s[j],16)>>(x&3))&1}function word(x){let w=0n;for(let i=0;i<37;i++)if(bit(masks[i],x))w|=1n<<BigInt(i);return w}
let careHex=masks[37],P=[];for(let i=careHex.length-1;i>=0;i--){let k=parseInt(careHex[i],16);for(let j=0;j<4;j++)if(k>>j&1)P.push((careHex.length-1-i)*4+j)}
// Look for affine 4-flats in the actual entrance states restricted to care.
let attempts=0,flats=0,cert=null;
function rank(vs){let B=new Map();for(let v of vs){while(v){let k=v.toString(2).length;if(B.has(k))v^=B.get(k);else{B.set(k,v);break}}}return B.size}
function cube(base,dirs){let xs=Array.from({length:16},(_,i)=>dirs.reduce((x,d,j)=>i>>j&1?x^d:x,base));if(xs.some(x=>x<1||x>N||!bit(careHex,x)))return;let w=xs.map(word),Q=(1n<<36n)-1n,d=w[0]&Q,V=[1,2,4,8].map(i=>(w[i]&Q)^d);for(let i=0;i<16;i++)if((w[i]&Q)!==V.reduce((v,a,j)=>i>>j&1?v^a:v,d))return;if(rank(V)!==4)return;flats++;
let t=w.map(v=>Number(v>>36n));let anf=t.slice();for(let j=0;j<4;j++)for(let i=0;i<16;i++)if(i>>j&1)anf[i]^=anf[i^(1<<j)];let A=Array(4).fill(0n);for(let j=0;j<4;j++)for(let k=j+1;k<4;k++)if(anf[(1<<j)|(1<<k)]){A[j]^=1n<<BigInt(k);A[k]^=1n<<BigInt(j)}let degree=anf.some((v,i)=>v&&i.toString(2).replaceAll("0","").length>2)?3:2;let r=rank(A);if(degree>2||r===4)cert={xs,words:w.map(v=>v.toString(16)),dirs,rank:r,degree,anf};}
for(let x=16;x+15<=N&&!cert;x+=16){attempts++;cube(x,[1,2,4,8])}
let seed=1986;function rng(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
for(let t=0;t<300000&&!cert;t++){let x=P[rng()%P.length],dirs=[];while(dirs.length<4){let d=1<<(rng()%16);if(!dirs.includes(d))dirs.push(d)}attempts++;cube(x,dirs)}
const selected=Array.from({length:512},(_,i)=>P[Math.floor(i*P.length/512)]);const samples=selected.map(x=>word(x).toString(16).padStart(10,"0")).join("");
return {care:P.length,attempts,flats,cert,samples,selected}
}
const raw=fs.readFileSync(process.argv[2]);if(require('crypto').createHash('sha256').update(raw).digest('hex')!=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4')throw Error('SHA');console.log(JSON.stringify(witness(parse(raw.toString('base64'))),null,2));
