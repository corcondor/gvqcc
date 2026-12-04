// Phase-clean live subspace scheduling from bank_0_243 recipe.
function synth(C,f,w,raw,seed=1){
let j=JSON.parse(raw.replace(/(?<=[:[,])\s*(\d{16,})(?=\s*[,}\]])/g,'"$1"'));let sym=[C.ONE,...C.init2(w,0).slice(0,46).map(v=>v&C.ONE)],ss=[];
function bits(n){let a=[];while(n){let b=n&-n;n^=b;a.push(C.msb(b))}return a}
function val(v){return bits(BigInt(v)).reduce((a,i)=>a^sym[i],0n)}
for(let i=0;i<j.events.length;i++){let e=j.events[i];if(e.kind==="S"||e.kind==="O"){let a=val(e.a),b=val(e.b);ss.push({i,si:sym.length,kind:e.kind,a,b,p:a&b});sym.push(a&b)}}
let hi0=Array.from({length:1219},(_,i)=>i).filter(i=>(i&112)===0),group=new Map(hi0.map((x,i)=>[x,i])),H=(1n<<BigInt(hi0.length))-1n;
function project(v){let x=0n;for(let i=0;i<hi0.length;i++)if(v>>BigInt(hi0[i])&1n)x|=1n<<BigInt(i);return x}
let liftMasks=hi0.map(()=>0n);for(let i=0;i<1219;i++)liftMasks[group.get(i&~112)]|=1n<<BigInt(i);function lift(v){return bits(v).reduce((a,i)=>a^liftMasks[i],0n)}
function basis(vs=[]){let p=new Map,pm=0n;function add(v,c=0n){while(v){let h=C.msb(v);if(p.has(h)){let [a,b]=p.get(h);v^=a;c^=b}else{p.set(h,[v,c]);pm|=1n<<BigInt(h);return null}}return c}function reduce(v){let c=0n;while(v&pm){let h=C.msb(v&pm),[a,b]=p.get(h);v^=a;c^=b}return[v,c]}function solve(v){let [a,b]=reduce(v);return a===0n?b:null}vs.forEach((v,i)=>add(v,1n<<BigInt(i)));return{add,reduce,solve,get rank(){return p.size},get values(){return [...p.values()].map(x=>x[0])}}}
function intersection(vs,B){let a=basis(vs).values,b=basis(),out=[];for(let i=0;i<a.length;i++){let dep=b.add(B.reduce(a[i])[0],1n<<BigInt(i));if(dep!==null)out.push(bits(dep).reduce((v,j)=>v^a[j],0n))}return out}
function qbasis(vs){let B=basis(vs),pairs=[];for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){let k=vs.length+pairs.length;pairs.push([i,j]);B.add(vs[i]&vs[j],1n<<BigInt(k));if(B.rank===hi0.length)return {B,pairs}}return{B,pairs}}
let base=[H,...[0,1,2,3,7,8,9,10].map(i=>project(sym[i+1]))],first=ss.slice(0,82),O=ss.filter(s=>s.kind==="O");for(let s of first.slice(4))if(lift(project(s.p))!==s.p)throw Error("non-pure high initial");
for(let s of O){s.high=[project(s.a),project(s.b)];s.fan=Array.from({length:35},(_,i)=>i+11).filter(t=>BigInt(j.final[t])>>BigInt(s.si)&1n)}
let residual=Array.from({length:35},(_,b)=>{let v=sym[12+b]^val(j.final[11+b]);for(let s of O)if(s.fan.includes(11+b))v^=s.p;return v});
function closure(vs){let W=basis(vs),A=base.slice();for(let iter=0;iter<20;iter++){let Q=qbasis(A).B,inter=intersection(W.values,Q),B=basis(A),old=A.length;for(let v of inter)if(B.add(v)===null)A.push(v);if(A.length===W.rank||A.length===old)return A;}return A}
function random(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
function factor(target,vs,tries=100){let B=basis(vs),t=B.reduce(target)[0];if(!t)return{f:0n,g:0n,h:target};for(let z=0;z<tries;z++){let f=0n;if(z<vs.length&&z<12)f=vs[z];else for(let v of vs)if(random()&1)f^=v;if(f===0n||f===H)continue;let Q=basis(vs.map(v=>B.reduce(v&f)[0])),co=Q.solve(t);if(co===null)continue;let g=bits(co).reduce((a,i)=>a^vs[i],0n),h=target^(f&g);if(B.solve(h)===null)throw Error("factor");return{f,g,h}}return null}
let q=Array(128).fill(0n),live=new Set(Array.from({length:11},(_,i)=>i)),ops=[],gen=[{v:C.ONE,t:128,at:0}],report={added:0,erased:0,closureReject:0,factorReject:0,tryCount:0,minClosure:99};
for(let i=0;i<11;i++){q[i]=sym[i+1];gen.push({v:q[i],t:i,at:0})}
function qb(){let B=basis();B.add(C.ONE,1n<<128n);for(let i of live)B.add(q[i],1n<<BigInt(i));return B}
function linear(mask,t){let rr=[];for(let i of bits(mask)){if(i===128)rr.push([17,t]);else if(i!==t)rr.push([33,i,t])}return rr}
function prod(a,b,target,fan=[],phase=false){let B=qb(),x=B.solve(a),y=B.solve(b);if(x===null||y===null)throw Error("missing physical control");let mm=(1n<<128n)-1n,px=x&mm,py=y&mm;if(!px||!py||px===py){let p=a&b,co=B.solve(p);if(co===null)throw Error("dependent nonaffine");if(phase){for(let i of bits(co))ops.push(i===128?[128,0]:[144,i,0])}else for(let t of [target,...fan])ops.push(...linear(co,t));return}
if(!(px&~py)){[x,y]=[y,x];[px,py]=[py,px]}let u=bits(px&~py)[0],v=bits(py)[0];if(u===v||u===target||v===target)throw Error("alias");let p=[...linear(x,u),...linear(y,v)],gg=fan.map(t=>[33,target,t]);ops.push(...p,...gg,phase?[160,u,v,0]:[49,u,v,target],...gg.slice().reverse(),...p.slice().reverse())}
function phaseLin(h){let co=qb().solve(h);if(co===null)throw Error("phase lin");for(let i of bits(co))ops.push(i===128?[128,0]:[144,i,0])}
function phasePoly(p,vs){let a=factor(p,vs,18);if(a){if(a.f&&a.g)prod(lift(a.f),lift(a.g),-1,[],true);if(a.h)phaseLin(lift(a.h));return}let {B,pairs}=qbasis(vs),co=B.solve(p);if(co===null)throw Error("phase impossible");for(let i of bits(co)){if(i<vs.length)phaseLin(lift(vs[i]));else{let [x,y]=pairs[i-vs.length];prod(lift(vs[x]),lift(vs[y]),-1,[],true)}}}
for(let i=0;i<first.length;i++){let s=first[i],t=46+i;prod(s.a,s.b,t);q[t]=s.p;live.add(t);gen.push({v:s.p,t,at:ops.length})}
const hiW=()=>[H,...[0,1,2,3,7,8,9,10].map(i=>project(q[i])),...[...live].filter(i=>i>=50).map(i=>project(q[i]))];
const hiIds=()=>[128,0,1,2,3,7,8,9,10,...[...live].filter(i=>i>=50)];
function lambdaCandidates(F,vs){let R=vs.map(v=>F.reduce(v)[0]),rows=[];for(let i=0;i<hi0.length;i++){let c=0n;for(let j=0;j<R.length;j++)if(R[j]>>BigInt(i)&1n)c|=1n<<BigInt(j);if(c)rows.push(c)}return basis(rows).values}
function hyper(vs,L){let k=bits(L)[0];return vs.filter((_,i)=>i!==k).map((v,j)=>{let i=j<k?j:j+1;return (L>>BigInt(i)&1n)?v^vs[k]:v})}
function erase(L,expected=null){let vs=hiW(),ids=hiIds(),inds=bits(L),k=inds[0],t=ids[k],p=vs[k];if(t<50||t===128)throw Error("bad erase");for(let i of inds.slice(1)){let u=ids[i];if(u<50||u===128)throw Error("bad mix");ops.push([33,t,u]);q[u]^=q[t]}ops.push([80,t,0]);q[t]=0n;live.delete(t);phasePoly(p,hiW());report.erased++;return t}
function add(v,F){let vs=hiW();if(basis(vs).solve(v)!==null)return;let ids=hiIds(),Lbasis=lambdaCandidates(F,vs);if(!Lbasis.length)throw Error("no hyperplane");let chosen=null;for(let tr=0;tr<120;tr++){let L=tr<Lbasis.length?Lbasis[tr]:Lbasis.reduce((a,b)=>a^((random()&1)?b:0n),0n);if(!L)continue;report.tryCount++;let W=hyper(vs,L);let A=closure(W);report.minClosure=Math.min(report.minClosure,A.length);if(A.length!==W.length){report.closureReject++;continue}let fac=factor(v,W,100);if(!fac){report.factorReject++;continue}chosen={L,fac};break;}if(!chosen)throw Error("failed addition "+report.added+" candidates "+Lbasis.length+" report "+JSON.stringify(report));let t=erase(chosen.L);let {f,g,h}=chosen.fac;prod(lift(f),lift(g),t);let co=qb().solve(lift(h));if(co===null)throw Error("affine add");ops.push(...linear(co,t));q[t]=lift(v);live.add(t);gen.push({v:q[t],t,at:ops.length});report.added++}
for(let i=0;i<O.length;i++){let s=O[i],F=basis([...base,...O.slice(i).flatMap(s=>s.high)]);for(let v of s.high)add(v,F);if(!s.fan.length)throw Error("fan empty");prod(s.a,s.b,s.fan[0],s.fan.slice(1));}
let end=closure(hiW());if(end.length!==hiW().length)throw Error("final closure "+end.length);report.cleanupRank=end.length;while(end.length>base.length){end.pop();let F=basis(end),ls=lambdaCandidates(F,hiW());if(ls.length!==1)throw Error("cleanup dimension");erase(ls[0]);}
for(let i=3;i>=0;i--){let t=46+i,s=first[i];ops.push([80,t,0]);live.delete(t);q[t]=0n;prod(s.a,s.b,-1,[],true);report.erased++}
let GB=basis(gen.map(g=>g.v)),insert=new Map;for(let i=0;i<35;i++){let co=GB.solve(residual[i]);if(co===null)throw Error("residual outside global");for(let j of bits(co)){let a=gen[j],p=insert.get(a.at)||[];p.push(a.t===128?[17,11+i]:[33,a.t,11+i]);insert.set(a.at,p)}}
let result=[];for(let i=0;i<=ops.length;i++){result.push(...(insert.get(i)||[]));if(i<ops.length)result.push(ops[i])}
let t=C.parse(f["dfthcsos/angle_k_0.kmb"]),check=C.verify(t,result,w,0),packed=C.pack(t,result),round=C.verify(C.parse(packed),C.parse(packed).ops,w,0);return{report,check,round,packed,ops:result};
}
if(typeof module !== 'undefined') module.exports=synth;
