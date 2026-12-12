// node quadratic_basis.js path36.kmb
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

let chosen=[],basis=new Map();
const stride=Math.max(1,Math.floor(P.length/50000));
function lift(w){let x=w&((1n<<36n)-1n),v=1n,k=1n;for(let i=0;i<36;i++,k++)if(x>>BigInt(i)&1n)v|=1n<<k;for(let i=0;i<36;i++)for(let j=i+1;j<36;j++,k++)if((x>>BigInt(i)&1n)&&(x>>BigInt(j)&1n))v|=1n<<k;if(w>>36n&1n)v|=1n<<k;return v}
for(let i=0;i<P.length;i+=stride){let w=word(P[i]),v=lift(w);while(v){let k=v.toString(16).length*4-4+Math.floor(Math.log2(parseInt(v.toString(16)[0],16)));let a=basis.get(k);if(a===undefined){basis.set(k,v);chosen.push([P[i],w.toString(16).padStart(10,"0")]);break}v^=a}}
return {rank:basis.size,care:P.length,stride,checked:Math.ceil(P.length/stride),sample_sha_input:chosen.map(x=>x[1]).join(""),chosen};
}

const raw=fs.readFileSync(process.argv[2]);if(require('crypto').createHash('sha256').update(raw).digest('hex')!=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4')throw Error('SHA');console.log(JSON.stringify(witness(parse(raw.toString('base64'))),null,2));
