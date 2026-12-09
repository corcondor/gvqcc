// SPDX-License-Identifier: MIT
// Research only: CPU arithmetic model, NOT a quantum decoder or paid measurement.
function runAudit(){
 const N=4095, poly=0x1053;
 const exp=new Uint16Array(2*N),log=new Int32Array(4096);log.fill(-1);
 let x=1; for(let i=0;i<N;i++){if(log[x]!==-1)throw Error("not primitive");exp[i]=exp[i+N]=x;log[x]=i;x<<=1;if(x&4096)x^=poly;}if(x!==1)throw Error("field");
 const mul0=(a,b)=>a&&b?exp[log[a]+log[b]]:0, inv0=a=>{if(!a)throw Error("inverse zero");return exp[N-log[a]];};
 let counts={},stage="";const inc=(k,n=1)=>{let s=counts[stage]??(counts[stage]={mul:0,inv:0,sq:0});s[k]+=n;};
 const mul=(a,b)=>{inc("mul");return mul0(a,b)},inv=a=>{inc("inv");return inv0(a)},sq=a=>{inc("sq");return mul0(a,a)};
 const zeros=n=>Array(n).fill(0);
 const trim=a=>{while(a.length>1&&!a[a.length-1])a.pop();return a};
 const parity=a=>{let v=0;while(a){v^=1;a&=a-1}return v};
 const xorInto=(a,b)=>{for(let i=0;i<a.length;i++)a[i]^=b[i];return a};
 const same=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
 const cache=new Map();
 function basis(n){
   if(cache.has(n))return cache.get(n);
   if(n>4096)throw Error("interp points");
   const powers=Array.from({length:n},(_,t)=>{const p=zeros(n);p[0]=1;for(let j=1;j<n;j++)p[j]=mul0(p[j-1],t);return p});
   let p=[1];for(let t=0;t<n;t++){let out=zeros(p.length+1);for(let j=0;j<p.length;j++){out[j]^=mul0(t,p[j]);out[j+1]^=p[j]}p=out}
   const L=Array.from({length:n},(_,t)=>{const a=zeros(n);a[n-1]=1;for(let j=n-2;j>=0;j--)a[j]=p[j+1]^mul0(t,a[j+1]);let den=0;for(let j=0;j<n;j++)den^=mul0(a[j],powers[t][j]);const z=inv0(den);return a.map(v=>mul0(v,z))});
   const z={powers,L};cache.set(n,z);return z;
 }
 function dot0(a,b){let v=0;for(let i=0;i<a.length;i++)v^=mul0(a[i],b[i]);return v}
 // Fixed evaluation/interpolation: every variable-variable pointwise product is counted.
 function prod(a,b,limit=a.length+b.length-1){
   const n=a.length+b.length-1, len=Math.min(limit,n);if(!len)return [];
   const out=zeros(len);
   if(a.length*b.length<=n){
     for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<len;j++)out[i+j]^=mul(a[i],b[j]);return out
   }
   const {powers,L}=basis(n);
   for(let t=0;t<n;t++){const c=mul(dot0(a,powers[t]),dot0(b,powers[t]));for(let k=0;k<len;k++)out[k]^=mul0(c,L[t][k]);}
   return out;
 }
 function pad(a,n){return Array.from({length:n},(_,i)=>a[i]||0)}
 function recip(D,n){
   if(D[0]!==1)throw Error("nonmonic reciprocal");
   let g=[1];while(g.length<n){const m=Math.min(2*g.length,n);const f=zeros(m);for(let i=0;i<g.length&&2*i<m;i++)f[2*i]=sq(g[i]);g=pad(prod(D.slice(0,m),f,m),m)}return g;
 }
 // Independent raw moment recurrence, not an inherited KMB or root finder.
 function recurrence(s){
   let C=[1],B=[1],L=0,lag=1,ib=1;
   for(let n=0;n<s.length;n++){
     let d=s[n];for(let j=1;j<=L;j++)d^=mul(C[j]||0,s[n-j]);
     if(!d){lag++;continue}
     const T=C.slice(),z=mul(d,ib);C=pad(C,Math.max(C.length,B.length+lag));
     for(let j=0;j<B.length;j++)C[j+lag]^=mul(z,B[j]);
     if(2*L<=n){L=n+1-L;B=T;ib=inv(d);lag=1}else lag++;
   }
   C=pad(C,L+1);return C;
 }
 function modFactory(D,G){
   const r=D.length-1,F=D.slice().reverse();
   function mod(A){A=trim(A.slice());if(A.length<=r)return pad(A,r);
     const k=A.length-r;
     let q=pad(prod(A.slice(r).reverse(),G.slice(0,k),k),k).reverse();
     let rem=pad(prod(q,F.slice(0,r),r),r);for(let i=0;i<r;i++)rem[i]^=A[i]||0;return rem
   }
   function square(A){const B=zeros(2*r-1);for(let i=0;i<r;i++)B[2*i]=sq(A[i]);return mod(B)}
   function timesX(A){const lead=A[r-1],B=[0,...A.slice(0,-1)];for(let i=0;i<r;i++)B[i]^=mul(lead,F[i]);return B}
   function powerX(n){let A=pad([1],r);for(const bit of n.toString(2)){A=square(A);if(bit==="1")A=timesX(A)}return A}
   function mult(A,B){return mod(prod(A,B))}
   return {powerX,mult,mod,square};
 }
 function mobius(n){let v=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;v=-v;if(n%p===0)return 0;while(n%p===0)n/=p}return n>1?-v:v}
 function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
 const primePowers=[{p:13,a:1,q:13},{p:3,a:2,q:9},{p:7,a:1,q:7},{p:5,a:1,q:5}];
 function orderClasses(q,p,a){return Array.from({length:a+1},(_,b)=>Array.from({length:q},(_,t)=>t).filter(t=>q/gcd(q,t)===p**b))}
 function terminal(s){
   if(s.every(v=>!v))return [];
   if(!s[0])return null;
   const old=stage;stage="terminal";const root=mul(s[1],inv(s[0]));
   if(!root){stage=old;return null}
   let v=s[0];for(let i=1;i<s.length;i++){v=mul(v,root);if(v!==s[i]){stage=old;return null}}
   const e=mul(s[0],inv(root));stage=old;return [[log[root],e]]
 }
 function decode(s,remaining=primePowers,depth=0){
 const single=terminal(s);if(single!==null)return single;
 stage="recurrence";const D=recurrence(s),r=D.length-1;
 if(r<2||2*r>s.length)throw Error("rank");
 const F=D.slice().reverse();stage="numerator";
 const P=pad(prod(D,s.slice(0,r),r),r).reverse();
 const derivative=zeros(r);for(let i=1;i<F.length;i+=2)derivative[i-1]=F[i];
 function nonzero(a){return a.some(Boolean)}
 function divrem(A,B){
   let a=trim(A.slice()),b=trim(B.slice());if(!nonzero(b))throw Error("divide by zero");
   if(a.length<b.length)return {q:[0],rem:a};
   const q=zeros(a.length-b.length+1),lc=b[b.length-1],il=lc===1?1:inv(lc);
   for(let k=a.length-b.length;k>=0;k--){
     const j=k+b.length-1,lead=a[j];if(!lead)continue;const t=lc===1?lead:mul(lead,il);q[k]=t;
     for(let i=0;i<b.length-1;i++)a[k+i]^=mul(t,b[i]);a[j]=0;
   }
   return {q:trim(q),rem:trim(a)};
 }
 function rem(a,b){return divrem(a,b).rem}
 function exactDiv(a,b){if(b.length===1&&b[0]===1)return a.slice();const z=divrem(a,b);if(nonzero(z.rem))throw Error("inexact divisor");return z.q}
 function context(f){
   const d=f.length-1,D=f.slice().reverse(),G=recip(D,2*d);
   return {d,G,ring:modFactory(D,G)}
 }
 // Rank prediction from conditional uniform occupancy (mean k=degree*labels/q).
 // A bad prediction is rejected by an exact annihilation identity, never by a random check.
 function factorFromProjector(E,f,ctx,guess){
   const {d,G,ring}=ctx;E=pad(E,d);
   if(!nonzero(E))return [1];
   if(E[0]===1&&E.slice(1).every(v=>!v))return f;
   let k=Math.min(d,Math.max(1,guess));
   for(;;){
     stage="rank_certificate";
     if(k===d){
       // Entire sequence is sufficient by the Vandermonde rank theorem.
       const seq=pad(prod(E.slice().reverse(),G,2*d),2*d);
       const C=recurrence(seq),A=C.slice().reverse();
       if(!ring.mod(prod(E,A)).every(v=>!v))throw Error("full certificate");
       return A
     }
     const m=2*k,seq=pad(prod(E.slice().reverse().slice(0,m),G.slice(0,m),m),m),C=recurrence(seq);
     if(C.length-1<=k){
       const A=C.slice().reverse();
       if(ring.mod(prod(E,A)).every(v=>!v))return A
     }
     k=Math.min(d,2*k)
   }
 }
 function binomialGuess(d,capacity,subCapacity){
 // Conditional hypergeometric occupancy of a CRT coset. Exact integer weights.
 function choose(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
 if(capacity<d||subCapacity>capacity||subCapacity<1)throw Error("occupancy capacity");
 const w=Array.from({length:d+1},(_,k)=>choose(subCapacity,k)*choose(capacity-subCapacity,d-k));
 let best=1,min=null;
 for(let a=1;a<=d;a++){let score=0n;
   for(let k=1;k<=d;k++)if(w[k]){let g=a,cost=0;for(;;){cost+=2*d+4*g+2*g*g;if(g>=k||g===d)break;g=Math.min(d,2*g)}score+=BigInt(cost)*w[k]}
   if(min===null||score<min){min=score;best=a}
 }return best
}
 function descend(f,num,der,qs,capacity=N){
   f=trim(f.slice());if(f.length===1)return [];
   if(f[f.length-1]!==1)throw Error("not monic");
   if(f.length===2){
     stage="terminal";const root=f[0];if(!root||!der[0]||!num[0])throw Error("bad residue");
     return [[log[root],mul(num[0],inv(mul(root,der[0])))]]
   }
   if(!qs.length)throw Error("CRT incomplete");
   const {p,a,q}=qs[0],next=qs.slice(1),d=f.length-1;
   stage="jump";const ctx=context(f),ring=ctx.ring,h=ring.powerX(N/q);
   // Frobenius orbits modulo q: 13 and 5 each require zero general
   // polynomial products to generate all nonidentity powers of h.
   const hp=Array(q).fill(null);hp[0]=pad([1],d);hp[1]=h;
   function closeOrbit(start){let j=start;for(;;){let k=2*j%q;if(hp[k]!==null)break;hp[k]=ring.square(hp[j]);j=k}}
   closeOrbit(1);
   for(let j=2;j<q;j++)if(hp[j]===null){
     let pair=null;for(let k=1;k<q&&!pair;k++)if(hp[k]&&hp[(j-k+q)%q])pair=[k,(j-k+q)%q];
     if(!pair)throw Error("addition chain");hp[j]=ring.mult(hp[pair[0]],hp[pair[1]]);closeOrbit(j)
   }
   const residues=Array.from({length:q},(_,t)=>{const out=zeros(d);for(let j=0;j<q;j++){const c=exp[(N-((t*j*(N/q))%N))%N];for(let k=0;k<d;k++)out[k]^=mul0(c,hp[j][k])}return out});
   if(!same(residues.reduce((out,v)=>xorInto(out,v),zeros(d)),pad([1],d)))throw Error("projector sum");
   const cum=Array.from({length:a+1},(_,b)=>residues.reduce((out,v,t)=>{if(t%(q/(p**b))===0)xorInto(out,v);return out},zeros(d)));
   const classes=orderClasses(q,p,a);
   let ans=[],remainingFactor=f,degSum=0;
   for(let b=0;b<=a;b++){
     const exact=zeros(d);for(let c=0;c<=b;c++)if(mobius(p**(b-c))!==0)xorInto(exact,cum[c]);
     const independent=classes[b].reduce((out,t)=>xorInto(out,residues[t]),zeros(d));
     if(!same(exact,independent))throw Error("mobius");
     if(!nonzero(exact))continue;
     stage="sieve";
     const guess=binomialGuess(d,capacity,capacity*classes[b].length/q);
     let group=b===a?remainingFactor:factorFromProjector(exact,f,ctx,guess);
     if(group.length===1)throw Error("nonempty class factor");
     degSum+=group.length-1;remainingFactor=exactDiv(remainingFactor,group);
     let gnum=rem(num,group),gder=rem(der,group);
     const labels=classes[b];
     if(group.length===2||labels.length===1){ans.push(...descend(group,gnum,gder,next,capacity/q));continue}
     // Use the same quotient context for all labels of this order group.
     stage="sieve";const gc=context(group),total=group.length-1,initialGroup=group;
     let work=group;
     for(let t=0;t<labels.length&&work.length>1;t++){
       stage="sieve";const E=rem(residues[labels[t]],initialGroup);
       if(!nonzero(E))continue;
       const g=(t===labels.length-1)?work:factorFromProjector(E,initialGroup,gc,binomialGuess(total,capacity*labels.length/q,capacity/q));
       if(g.length===1)continue;
       stage="sieve";const subnum=rem(gnum,g),subder=rem(gder,g);work=exactDiv(work,g);
       ans.push(...descend(g,subnum,subder,next,capacity/q));
     }
     if(work.length!==1)throw Error("unclassified support");
   }
   if(degSum!==d||remainingFactor.length!==1)throw Error("degree partition");return ans
 }
 return descend(F,P,derivative,remaining)
}
 let state=0x6e624eb7;function rnd(n){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%n}
 function test(w,kind){
   let pool=Array.from({length:N},(_,i)=>i).filter(i=>kind===1?i%13===7:kind===2?gcd(i,N)===1:kind===3?i>=33:true);
   const e=[];for(let j=0;j<w;j++){const k=j+rnd(pool.length-j);[pool[j],pool[k]]=[pool[k],pool[j]];e.push([pool[j],1+rnd(N)])}
   const mask=Array.from({length:N},()=>rnd(4096)),s=zeros(70);
   for(const [pos,v] of e){let z=mul0(v,exp[pos]);for(let k=0;k<70;k++){s[k]^=z;z=mul0(z,exp[pos])}}
   counts={};stage="recurrence";const got=decode(s);
   const a=e.slice().sort((a,b)=>a[0]-b[0]),b=got.slice().sort((a,b)=>a[0]-b[0]);
   const phi=v=>v.reduce((z,[p,e])=>z^parity(mask[p]&e),0);
   if(JSON.stringify(a)!==JSON.stringify(b)||phi(a)!==phi(b))throw Error("decode mismatch w="+w+" kind="+kind);
   const restored=zeros(70);for(const [pos,v] of got){let z=mul0(v,exp[pos]);for(let k=0;k<70;k++){restored[k]^=z;z=mul0(z,exp[pos])}}
   if(!same(s,restored))throw Error("syndrome");
   return {weight:w,kind,counts,total:Object.values(counts).reduce((z,s)=>z+s.mul,0),inversions:Object.values(counts).reduce((z,s)=>z+s.inv,0),phase:phi(got)};
 }
 const records=[];for(let w=0;w<=35;w++)for(let kind=0;kind<4;kind++)records.push(test(w,kind));
 let full=records.filter(r=>r.weight===35);
 return {algorithm:"raw moments / arithmetic Mobius / Frobenius orbits / exact binomial-occupancy rank policy",field:"0x1053",seed:"0x6e624eb7",tests:records.length,errors:0,weight35:full,mean_products:records.reduce((s,x)=>s+x.total,0)/records.length,max_products:Math.max(...records.map(r=>r.total)),records};
}




console.log(JSON.stringify(runAudit(), null, 2));
