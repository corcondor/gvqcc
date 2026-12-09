// SPDX-License-Identifier: MIT
// Research-only arithmetic reference. No KMB or paid result.
function directAudit(){
 const N=4095,poly=0x1053,exp=new Uint16Array(2*N),log=new Int32Array(4096);log.fill(-1);let x=1;
 for(let i=0;i<N;i++){if(log[x]>=0)throw Error("not primitive");exp[i]=exp[i+N]=x;log[x]=i;x<<=1;if(x&4096)x^=poly}
 const m0=(a,b)=>a&&b?exp[log[a]+log[b]]:0;
 const i0=a=>{if(!a)throw Error("zero inverse");return exp[N-log[a]]};
 const zero=n=>Array(n).fill(0), mat=n=>Array.from({length:n},()=>zero(n));
 const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 const same=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
 const flat=A=>A.flat();
 let stage="",cnt={},nodes=0,splitChoices=[],rankTests=0;
 function stat(){return cnt[stage]??(cnt[stage]={mul:0,inv:0,unit:0,sq:0})}
 function mul(a,b){let z=stat();z.mul++;if(a===0||b===0||a===1||b===1)z.unit++;return m0(a,b)}
 function inv(a){stat().inv++;return i0(a)}
 function mm(A,B){
   const n=A.length,k=B.length,m=B[0].length,C=Array.from({length:n},()=>zero(m));
   for(let i=0;i<n;i++)for(let j=0;j<k;j++){const a=A[i][j];if(!a)continue;for(let t=0;t<m;t++){const b=B[j][t];if(b)C[i][t]^=mul(a,b)}}
   return C;
 }
 function mv(A,b){return A.map(row=>row.reduce((v,a,j)=>a&&b[j]?v^mul(a,b[j]):v,0))}
 function addv(a,b){return a.map((x,i)=>x^b[i])}
 function scaleadd(a,b,c){for(let i=0;i<a.length;i++)a[i]^=m0(c,b[i]);return a}
 function rank(A){
   A=A.map(r=>r.slice());let r=0;
   for(let j=0;j<A[0].length&&r<A.length;j++){
     let i=r;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
     [A[r],A[i]]=[A[i],A[r]];const p=inv(A[r][j]);for(let k=r+1;k<A.length;k++){if(!A[k][j])continue;const z=mul(A[k][j],p);A[k][j]=0;for(let l=j+1;l<A[k].length;l++)if(A[r][l])A[k][l]^=mul(z,A[r][l])}r++;
   }return r
 }
 function solve(A,B){
   A=A.map((row,i)=>row.concat(B[i]));const n=B.length,cols=A[0].length;
   for(let j=0;j<n;j++){let i=j;while(i<n&&!A[i][j])i++;if(i===n)throw Error("singular pencil");
     [A[j],A[i]]=[A[i],A[j]];const p=inv(A[j][j]);for(let k=j+1;k<cols;k++)if(A[j][k])A[j][k]=mul(A[j][k],p);A[j][j]=1;
     for(let i=0;i<n;i++){if(i===j||!A[i][j])continue;const z=A[i][j];A[i][j]=0;for(let k=j+1;k<cols;k++)if(A[j][k])A[i][k]^=mul(z,A[j][k])}
   }return A.map(row=>row.slice(n))
 }
 function tr(A){return A[0].map((_,j)=>A.map(row=>row[j]))}
 function pow(A,k){
   let B=null;for(const b of k.toString(2)){if(B)B=mm(B,B);if(b==="1")B=B?mm(B,A):A}return B??eye(A.length);
 }
 function choose(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
 const cost=(k)=>k===0?0:k===1?1:k*k*k;
 // Exact hypergeometric expected proxy for remaining matrix work; only selects order.
 function plan(w,remaining,capacity){
   const den=choose(capacity,w);
   let best=null,score=null;
   for(const q of remaining){
     let n=capacity/q, e=0n;for(let k=0;k<=w;k++)e+=choose(n,k)*choose(capacity-n,w-k)*BigInt(cost(k));
     // Matrix exponent power count plus q vector operations + anticipated recursive cubic work.
     const bits=(N/q).toString(2);const steps=bits.length-1+bits.split("1").length-2;
     const z=den*BigInt(steps*w*w*w+2*(q-1)*w*w)+BigInt(24*q)*e;
     if(score===null||z<score){score=z;best=q}
   }return best
 }
 function mu(n){let sign=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;sign=-sign;if(n%p===0)return 0}return n>1?-sign:sign}
 function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
 function terminal(s){
   if(!s.some(Boolean))return [];
   if(!s[0])return null;stage="singleton";const x=mul(s[1],inv(s[0]));if(!x)return null;
   let y=s[0];for(let i=1;i<s.length;i++){y=mul(y,x);if(y!==s[i])return null}
   return [[log[x],mul(s[0],inv(x))]];
 }

const fixedCache=new Map();
function fixedBasis(n){
 if(fixedCache.has(n))return fixedCache.get(n);
 const powers=Array.from({length:n},(_,t)=>{const a=zero(n);a[0]=1;for(let j=1;j<n;j++)a[j]=m0(a[j-1],t);return a});
 let P=[1];for(let t=0;t<n;t++){const b=zero(P.length+1);for(let j=0;j<P.length;j++){b[j]^=m0(t,P[j]);b[j+1]^=P[j]}P=b}
 const L=Array.from({length:n},(_,t)=>{const a=zero(n);a[n-1]=1;for(let j=n-2;j>=0;j--)a[j]=P[j+1]^m0(t,a[j+1]);let den=0;for(let j=0;j<n;j++)den^=m0(a[j],powers[t][j]);const z=i0(den);return a.map(v=>m0(v,z))});
 const b={powers,L};fixedCache.set(n,b);return b;
}
function guessRank(total,cap,whole){
 const ub=Math.min(total,cap);if(ub<=1)return ub;
 const weights=Array.from({length:ub+1},(_,k)=>choose(cap,k)*choose(whole-cap,total-k));
 let best=1,score=null;
 for(let g=1;g<=ub;g++){
   let z=0n;for(let k=1;k<=ub;k++){if(!weights[k])continue;let t=g,c=0;for(;;){c+=t*t*t;if(t>=k||t===ub)break;t=Math.min(ub,2*t)}z+=BigInt(c)*weights[k]}
   if(score===null||z<score){score=z;best=g}
 }
 return best;
}
function certifyRanks(ss,total,caps,whole){
 stage="rank_conservation";
 const k=ss.length, lo=ss.map(v=>v.some(Boolean)?1:0), hi=ss.map((v,i)=>lo[i]?Math.min(caps[i],total):0),g=lo.map(()=>0);
 if(lo.reduce((a,b)=>a+b,0)>total)throw Error("too many nonempty classes");
 for(;;){
   let sum=lo.reduce((a,b)=>a+b,0);
   if(sum===total)return lo;
   for(let i=0;i<k;i++)hi[i]=Math.min(hi[i],total-sum+lo[i]);
   let pick=-1,score=-1;
   for(let i=0;i<k;i++)if(hi[i]>lo[i]){
      let next=Math.min(hi[i],g[i]?Math.max(g[i]+1,2*g[i]):Math.max(2,guessRank(total,caps[i],whole)));
      // Pick highest uncertainty per cubic arithmetic cost, not dependent on hidden support.
      let z=(hi[i]-lo[i])/(next*next*next);
      if(z>score){pick=i;score=z}
   }
   if(pick<0)throw Error("conservation failed");
   let i=pick, size=Math.min(hi[i],g[i]?Math.max(g[i]+1,2*g[i]):Math.max(2,guessRank(total,caps[i],whole)));
   if(2*size>ss[i].length)throw Error("insufficient moments");
   const v=rank(Array.from({length:size},(_,a)=>Array.from({length:size},(_,b)=>ss[i][a+b])));rankTests++;
   g[i]=size;lo[i]=Math.max(lo[i],v);
   if(size>=hi[i])hi[i]=v;
 }
}

function decode(s,remaining=[13,9,7,5],capacity=N,certifiedRank=null){
   nodes++;
   if(!s.some(Boolean)){if(certifiedRank!==null&&certifiedRank!==0)throw Error("zero rank");return []}
   const m=s.length>>1;
   let w=certifiedRank;
   if(w===null){stage="rank";w=rank(Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>s[i+j])));rankTests++}
   if(w===1){stage="singleton";if(!s[0]||!s[1])throw Error("rank-one amplitude");const root=mul(s[1],inv(s[0]));return [[log[root],mul(s[0],inv(root))]]}
   if(w<2||w>m||!remaining.length)throw Error("bad rank");
   const A=Array.from({length:w},(_,i)=>Array.from({length:w},(_,j)=>s[i+j]));
   const B=Array.from({length:w},(_,i)=>Array.from({length:w},(_,j)=>s[i+j+1]));
   stage="pencil";const C=solve(A,B),T=tr(C);
   const q=plan(w,remaining,capacity),rest=remaining.filter(v=>v!==q),p=q===9?3:q,a=q===9?2:1;
   splitChoices.push({w,q,capacity});
   const e0=zero(w);e0[0]=1;
   const cache=Array(q).fill(null);cache[0]=e0;
   // Build Frobenius on the whole pencil without extracting a scalar locator.
   stage="frobenius_basis";const cols=[e0];for(let i=1;i<w;i++)cols.push(mv(C,mv(C,cols[i-1])));
   const F=tr(cols);
   function square(v){return mv(F,v.map(x=>{stat().sq++;return m0(x,x)}))}
   function xp(k){let v=e0;for(const b of k.toString(2)){v=square(v);if(b==="1")v=mv(C,v)}return v}
   stage="power";
   for(let j=1;j<q;j++)if(cache[j]===null){
      let k=j;cache[k]=xp((N/q)*j);
      for(;;){let t=2*k%q;if(cache[t]!==null)break;cache[t]=square(cache[k]);k=t}
   }
   // Extend the raw Hankel block by the matrix pencil only; no scalar recurrence solver.
   stage="extension";const ext=s.slice(0,2*w);let tail=ext.slice(w);
   for(let j=0;j<w-2;j++){tail=mv(T,tail);ext.push(tail[w-1])}
   const n=2*w-1;
   // Fixed Lagrange transposed multiplication: H_{ij}=sum_l d_l*t_l^(i+j).
   // Every d_l and polynomial value depends on the raw input; 2n products per nontrivial character.
   const {powers,L}=fixedBasis(n);
   const dot=(a,b)=>a.reduce((v,x,i)=>v^m0(x,b[i]),0);
   const d0=L.map(row=>dot(ext.slice(0,n),row)),d1=L.map(row=>dot(ext.slice(w,w+n),row));
   stage="projection";const rows=[s.slice(0,2*w)];
   for(let j=1;j<q;j++){
      const out=zero(2*w);
      for(let l=0;l<n;l++){const z=dot(cache[j],powers[l].slice(0,w)),u=mul(d0[l],z),v=mul(d1[l],z);for(let i=0;i<w;i++){out[i]^=m0(u,powers[l][i]);out[w+i]^=m0(v,powers[l][i])}}
      rows.push(out)
   }
   const res=Array.from({length:q},(_,t)=>{let y=zero(2*w);for(let j=0;j<q;j++)scaleadd(y,rows[j],exp[(N-((t*j*(N/q))%N))%N]);return y});
   if(!same(res.reduce((a,b)=>addv(a,b),zero(2*w)),s.slice(0,2*w)))throw Error("projectors don't sum");
   const cum=Array.from({length:a+1},(_,b)=>res.reduce((z,v,t)=>t%(q/(p**b))===0?addv(z,v):z,zero(2*w)));
   const classes=Array.from({length:a+1},(_,b)=>Array.from({length:q},(_,i)=>i).filter(i=>q/gcd(q,i)===p**b));
   const exacts=Array.from({length:a+1},(_,b)=>{const z=zero(2*w);for(let c=0;c<=b;c++)if(mu(p**(b-c)))scaleadd(z,cum[c],1);return z});
   // Verify Mobius identity independently by grouping character residues.
   for(let b=0;b<=a;b++)if(!same(exacts[b],classes[b].reduce((z,t)=>addv(z,res[t]),zero(2*w))))throw Error("Mobius mismatch");
   const gr=certifyRanks(exacts,w,classes.map(c=>capacity*c.length/q),capacity);
   let out=[];
   for(let b=0;b<=a;b++){
     if(!gr[b])continue;
     if(gr[b]===1){out.push(...decode(exacts[b],rest,capacity*classes[b].length/q,1));continue}
     if(classes[b].length===1){out.push(...decode(exacts[b],rest,capacity/q,gr[b]));continue}
     const ss=classes[b].map(i=>res[i]),rr=certifyRanks(ss,gr[b],ss.map(()=>capacity/q),capacity*classes[b].length/q);
     for(let j=0;j<ss.length;j++)if(rr[j])out.push(...decode(ss[j],rest,capacity/q,rr[j]));
   }
   if(out.length!==w)throw Error("rank mismatch after CRT");
   return out
}
 let state=0x6e624eb7;function rnd(n){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%n}
 function parity(a){let z=0;while(a){z^=1;a&=a-1}return z}
 function test(w,kind){
   const pool=Array.from({length:N},(_,i)=>i).filter(i=>kind===1?i%13===7:kind===2?gcd(i,N)===1:kind===3?i>=33:true);
   const e=[];for(let j=0;j<w;j++){let k=j+rnd(pool.length-j);[pool[j],pool[k]]=[pool[k],pool[j]];e.push([pool[j],1+rnd(N)])}
   const mask=Array.from({length:N},()=>rnd(4096)),s=zero(70);
   function moments(e){const y=zero(70);for(const [pos,v] of e){let z=m0(v,exp[pos]);for(let k=0;k<70;k++){y[k]^=z;z=m0(z,exp[pos])}}return y}
   const raw=moments(e);stage="";cnt={};nodes=0;splitChoices=[];rankTests=0;
   const got=decode(raw).sort((a,b)=>a[0]-b[0]),want=e.sort((a,b)=>a[0]-b[0]);
   const phase=a=>a.reduce((z,[i,v])=>z^parity(mask[i]&v),0);
   if(JSON.stringify(got)!==JSON.stringify(want)||!same(moments(got),raw)||phase(got)!==phase(want))throw Error("mismatch");
   return {w,kind,phase:phase(got),nodes,rankTests,choices:splitChoices,counts:cnt,total:Object.values(cnt).reduce((a,v)=>a+v.mul,0),nontrivial:Object.values(cnt).reduce((a,v)=>a+v.mul-v.unit,0),inversions:Object.values(cnt).reduce((a,v)=>a+v.inv,0)};
 }
 const records=[];for(let w=0;w<=35;w++)for(let kind=0;kind<4;kind++)records.push(test(w,kind));
 return {algorithm:"direct Hankel pencil / arithmetic Mobius / Frobenius vector transport / exact binomial rank conservation",tests:records.length,errors:0,mean:records.reduce((a,b)=>a+b.total,0)/records.length,weight35:records.filter(v=>v.w===35),records};
}


console.log(JSON.stringify(directAudit(),null,2));
