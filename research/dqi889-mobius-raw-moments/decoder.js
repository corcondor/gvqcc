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
   return {powerX,mult};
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
   stage="recurrence";const D=recurrence(s),r=D.length-1;if(r<2||2*r>s.length)throw Error("invalid rank "+r);
   if(!remaining.length)throw Error("non-singleton after CRT");
   const {p,a,q}=remaining[0], next=remaining.slice(1);
   // A short linear functional on the Hankel quotient, extended by exact reciprocity.
   stage="extension";const n=3*r-1,G=recip(D,n),P=pad(prod(D,s.slice(0,r),r),r),ext=pad(prod(P,G,n),n);
   if(!same(ext.slice(0,2*r),s.slice(0,2*r)))throw Error("recurrence extension");
   const {powers,L}=basis(n),dual=L.map(row=>dot0(ext,row));
   stage="jump";const ring=modFactory(D,G),h=ring.powerX(N/q);
   let h_j=pad([1],r), rows=[ext.slice(0,2*r)];
   // Transposed product on moment functional. No unknown roots are supplied.
   for(let j=1;j<q;j++){
     stage="jump";h_j=j===1?h:ring.mult(h_j,h);
     stage="projection";const out=zeros(2*r);
     for(let t=0;t<n;t++){const c=mul(dot0(h_j,powers[t]),dual[t]);for(let k=0;k<2*r;k++)out[k]^=mul0(c,powers[t][k]);}
     rows.push(out)
   }
   // CRT Fourier projectors: fixed scalar multiplications, free linear model only.
   const residues=Array.from({length:q},(_,t)=>{const out=zeros(2*r);for(let j=0;j<q;j++){const c=exp[(N-((t*j*(N/q))%N))%N];for(let k=0;k<out.length;k++)out[k]^=mul0(c,rows[j][k]);}return out});
   if(!same(residues.reduce((out,v)=>xorInto(out,v),zeros(2*r)),s.slice(0,2*r)))throw Error("partition");
   const cum=Array.from({length:a+1},(_,b)=>residues.reduce((out,v,t)=>{if(t%(q/(p**b))===0)xorInto(out,v);return out},zeros(2*r)));
   const classes=orderClasses(q,p,a);
   const ans=[];
   for(let b=0;b<=a;b++){
     // Actual integer Mobius inversion over p-power divisor lattice.
     const exact=zeros(2*r);for(let c=0;c<=b;c++)if(mobius(p**(b-c))!==0)xorInto(exact,cum[c]);
     const independent=classes[b].reduce((out,t)=>xorInto(out,residues[t]),zeros(2*r));
     if(!same(exact,independent))throw Error("mobius");
     const v=terminal(exact);if(v!==null){ans.push(...v);continue}
     for(const t of classes[b])ans.push(...decode(residues[t],next,depth+1));
   }
   return ans;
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
 return {algorithm:"raw moment quotient / CRT character projection / arithmetic Mobius",field:"0x1053",seed:"0x6e624eb7",tests:records.length,errors:0,weight35:full,mean_products:records.reduce((s,x)=>s+x.total,0)/records.length,max_products:Math.max(...records.map(r=>r.total)),records};
}
console.log(JSON.stringify(runAudit(), null, 2));
