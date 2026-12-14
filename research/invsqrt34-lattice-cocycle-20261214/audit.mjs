// Research only. No new KMB or score claim.
// Run: node research/invsqrt34-lattice-cocycle-20261214/audit.mjs
// Parent KMB attribution and licence: see upstream NOTICE and LICENSE.txt.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const bytes=readFileSync(new URL('../invsqrt36-encoded-regions-20261213/next/early36.kmb',import.meta.url));
if(createHash('sha256').update(bytes).digest('hex')!=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2')throw Error('parent SHA mismatch');
const d=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),u32=i=>d.getUint32(i,true),u64=i=>Number(d.getBigUint64(i,true));
let cols={};for(let p=104;p<bytes.length;){let k=u64(p),n=u64(p+8);p+=16;cols[k]=[p,n];p+=n;}
let ix=Array(10).fill(0);const take=k=>u32(cols[k][0]+4*ix[k]++),ops=[],wc=[[],[7],[5,6],[2,3,4]];
for(let i=0;i<cols[1][1];i++){let raw=bytes[cols[1][0]+i];ops.push([raw&127,wc[(raw>>4)&3].map(take),raw&64?take(8):null,raw&128?take(9):null]);}
function match(i){let p=ops.slice(i,i+6);if(p.length!==6||p.some(o=>o[3]!=null)||p.map(o=>o[0]).join()!=="33,33,49,33,33,33")return;let [c,a]=p[0][1],[cc,b]=p[1][1],[aa,bb,t]=p[2][1];if(cc!==c||aa!==a||bb!==b||new Set([a,b,c,t]).size!==4)return;if(p[3][1].join()!==[c,a].join()||p[4][1].join()!==[c,t].join()||p[5][1].join()!==[a,b].join())return;return {i,a,b,c,t};}
let ms=new Map(),depth=0;for(let i=0;i<ops.length;i++){let o=ops[i];if(!depth){let m=match(i);if(m)ms.set(i,m);}if(o[0]===1)depth+=o[3]==null?-1:1;}
let blocks=[];for(let [i,m] of ms){if((ms.get(i-7)?.t===m.c&&ops[i-1][0]===80)||(ms.get(i-6)?.t===m.c))continue;let b=[m],p=i+6;while(p<ops.length){if(ops[p][0]===80&&ops[p][1][0]===b.at(-1).c&&ops[p][3]==null)p++;let z=ms.get(p);if(!z||z.c!==b.at(-1).t)break;b.push(z);p+=6;}if(b.length>=2)blocks.push(b);}
let wanted=[];for(let r=0;r<blocks.length-1;r++){let x=blocks[r],y=blocks[r+1],indices=[];for(let i=1;i<Math.min(x.length,y.length);i++)if(x[i].a===y[i].a&&x[i-1].b===y[i].b)indices.push(i);if(indices.length>=3)wanted.push({r,indices});}
const needed=new Set(wanted.flatMap(x=>[x.r,x.r+1])),cuts=new Map();
for(let [r,b] of blocks.entries())if(needed.has(r))for(let [k,z] of b.entries())cuts.set(z.i,{r,k,z});
const N=3133452,ones=(1n<<BigInt(N))-1n;
function pattern(k){let half=1<<k,period=2*half;let t=((1n<<BigInt(half))-1n)<<BigInt(half);while(period<N+1){t|=t<<BigInt(period);period*=2;}return (t>>1n)&ones;}
let q=Array.from({length:36},(_,k)=>k<22?pattern(k):0n),cb=Array(u32(24)).fill(0),stk=[true],rows=new Map();
let pairs=0,excluded=[],cellChecks=0,scalarChecks=0,phaseChecks=0,viol=0,scalarViol=0,phaseViol=0;
const maj=(a,b,c)=>(a&b)^((a^b)&c);
for(let i=0;i<=Math.max(...cuts.keys());i++){
 if(cuts.has(i)){let {r,k,z}=cuts.get(i),a=q[z.a],b=q[z.b],c=q[z.c],X=a^b,Y=a^c;if(!rows.has(r))rows.set(r,[]);rows.get(r).push({a,b,c,carry:maj(a,b,c),sum:a^b^c,X,Y,L:X^Y,P:X&Y,i,target:q[z.t]});
 if(k===blocks[r].length-1){let w=wanted.find(t=>t.r===r-1);if(w){let p=rows.get(r-1),t=rows.get(r),ind=w.indices,beta=p[ind[0]-1].sum^t[ind[0]].b;
 if(p.some(z=>z.target!==0n)||t.some(z=>z.target!==0n)||ind.some(i=>p[i].a!==t[i].a||(p[i-1].sum^t[i].b)!==beta)){excluded.push({start:p[0].i,next:t[0].i});}
 else{pairs++;for(let i of ind){let D=p[i].a^p[i-1].a,LL=t[i].X^beta^D,PP=p[i].Y^D;cellChecks++;if(LL!==p[i-1].L||PP!==p[i-1].P||(LL&PP)!==0n)viol++;phaseChecks++;if(t[i].c!==(t[i].a^t[i].L^p[i-1].L^beta^D))phaseViol++;if(ind.includes(i+1)){let rhs=p[i].L^beta^((p[i-1].L^beta^D)&(ones^t[i].L));scalarChecks++;if(rhs!==t[i+1].L)scalarViol++;}}}rows.delete(r-1);}for(let old of rows.keys())if(old<r-1)rows.delete(old);}}
 let [c,w,m,co]=ops[i],g=stk.at(-1)&&(co==null||Boolean(cb[co&0x7fffffff])!==Boolean(co>>>31));
 if(c===1){if(co!=null)stk.push(g);else stk.pop();}
 else if(g){if(c===17)q[w[0]]^=ones;else if(c===33)q[w[1]]^=q[w[0]];else if(c===49)q[w[2]]^=q[w[0]]&q[w[1]];else if(c===34||c===50){let a=w[w.length-2],b=w[w.length-1],t=q[a]^q[b];if(c===50)t&=q[w[0]];q[a]^=t;q[b]^=t;}else if(c===80){cb[m]=0;q[w[0]]=0n;}else if(c===64||c===65)cb[m]=c-64;else if(c===66)cb[m]^=1;}
}
let report={scope:"all legal inputs, fixed all-zero HMR outcomes; data predicates only, no native phase simulation",N,pairs,excluded,cellChecks,cellInstances:cellChecks*N,viol,scalarChecks,scalarInstances:scalarChecks*N,scalarViol,phaseChecks,phaseInstances:phaseChecks*N,phaseViol};
console.log(JSON.stringify(report,null,2));
if(pairs!==24||cellChecks!==145||scalarChecks!==121||phaseChecks!==145||viol||scalarViol||phaseViol)throw Error('lattice audit mismatch');
