// SPDX-License-Identifier: MIT
// Research-only arithmetic reference. No KMB or paid result.
function directAudit(mode="adaptive"){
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


const charts=new Map();let factorCache=new Map();
function linear(A,b){return A.map(r=>r.reduce((v,x,i)=>v^m0(x,b[i]),0))}
function dotFixed(a,b){return a.reduce((z,x,i)=>z^m0(x,b[i]),0)}
function nodesChart(n,start){
 const x=Array.from({length:n},(_,i)=>start+i),V=Array.from({length:n},()=>zero(n));for(let j=0;j<n;j++){V[0][j]=1;for(let i=1;i<n;i++)V[i][j]=m0(V[i-1][j],x[j])}
 let P=[1];for(const t of x){let q=zero(P.length+1);for(let j=0;j<P.length;j++){q[j]^=m0(t,P[j]);q[j+1]^=P[j]}P=q}
 const I=x.map(t=>{let q=zero(n);q[n-1]=1;for(let i=n-2;i>=0;i--)q[i]=P[i+1]^m0(t,q[i+1]);let v=0;for(let i=n-1;i>=0;i--)v=m0(v,t)^q[i];const u=i0(v);return q.map(a=>m0(u,a))});
 return {x,V,I,P:P.slice(0,n)}
}
function chart(n){
 if(!charts.has(n)){let a=nodesChart(n,0),b=nodesChart(n,n);let e=zero(n);e[n-1]=1;
 charts.set(n,{a,b,e,ae:linear(a.I,e),be:linear(b.I,e),den:a.x.map(x=>b.x.map(y=>i0(x^y))),bIT:tr(b.I),bVT:tr(b.V)})}
 return charts.get(n);
}

const symmetricCharts=new Map();
function symmetricChart(n){
 if(!symmetricCharts.has(n)){const a=nodesChart(n,0),e=zero(n);e[n-1]=1;
 symmetricCharts.set(n,{a,b:a,e,ae:linear(a.I,e),be:linear(a.I,e),den:a.x.map(x=>a.x.map(y=>x===y?0:i0(x^y))),bIT:tr(a.I),bVT:tr(a.V)})}
 return symmetricCharts.get(n);
}


function factorH(A){
 const n=A.length,key=A.map(r=>r.join(",")).join(";");
 if(factorCache.has(key))return factorCache.get(key);
 const ch=symmetricChart(n),{a,ae,den}=ch;
 const u=zero(n);for(let i=0;i<n-1;i++)u[i]=dotFixed(A[i],a.P)^A[i+1][n-1];
 const gu=linear(a.I,u);
 function root(x){stat().sq+=11;return x?exp[(log[x]*2048)%N]:0}
 function square(x){stat().sq++;return m0(x,x)}
 const diag=a.I.map(row=>row.reduce((z,c,k)=>z^m0(m0(c,c),A[k][k]),0));
 const K={ids:Array.from({length:n},(_,i)=>i),g:gu,h:ae.slice(),u:diag.map(root)};
 function take(B,idx){return {ids:idx.map(i=>B.ids[i]),g:idx.map(i=>B.g[i]),h:idx.map(i=>B.h[i]),u:idx.map(i=>B.u[i])}}
 function off(B,C,i,j){return m0(mul(B.g[i],C.h[j])^mul(B.h[i],C.g[j]),den[B.ids[i]][C.ids[j]])}
 function entry(B,i,j){return i===j?square(B.u[i]):off(B,B,i,j)}
 function crossCost(r,p,b){return Math.min((2+b)*r*p,2*b*(r+p))}
 function mvCost(m,b){return Math.min(m*(m-1)+b*m*m,5*b*m)}
 const dp=[{cost:0,split:0},{cost:2,split:0}];
 for(let m=2;m<=n;m++){
    let best=null;
    for(let k=1;k<m;k++){let z=dp[k].cost+dp[m-k].cost+2*crossCost(m-k,k,3)+(k===1?0:mvCost(k,3));
      if(!best||z<best.cost)best={cost:z,split:k}}
    dp.push(best);
 }
 function crossBatch(R,P,ys){
   const r=R.ids.length,p=P.ids.length,b=ys.length,ret=ys.map(()=>zero(r));
   if((2+b)*r*p<=2*b*(r+p)){
     for(let i=0;i<r;i++)for(let j=0;j<p;j++){
        const x=off(R,P,i,j);for(let k=0;k<b;k++)ret[k][i]^=mul(x,ys[k][j])
     }return ret
   }
   for(let k=0;k<b;k++){
     const y=ys[k],v=P.g.map((x,i)=>mul(x,y[i])),w=P.h.map((x,i)=>mul(x,y[i]));
     for(let i=0;i<r;i++){let a=0,c=0;for(let j=0;j<p;j++){const d=den[R.ids[i]][P.ids[j]];a^=m0(d,w[j]);c^=m0(d,v[j])}ret[k][i]=mul(R.g[i],a)^mul(R.h[i],c)}
   }return ret
 }
 function mvBatch(B,ys){
   const m=B.ids.length,b=ys.length,ret=ys.map(()=>zero(m));if(!m)return ret;
   if(m*(m-1)+b*m*m<=5*b*m){
      for(let i=0;i<m;i++){
        const d=square(B.u[i]);for(let k=0;k<b;k++)ret[k][i]^=mul(d,ys[k][i]);
        for(let j=i+1;j<m;j++){let x=entry(B,i,j);for(let k=0;k<b;k++){ret[k][i]^=mul(x,ys[k][j]);ret[k][j]^=mul(x,ys[k][i])}}
      }return ret
   }
   for(let k=0;k<b;k++){
     const y=ys[k],v=B.g.map((x,i)=>mul(x,y[i])),w=B.h.map((x,i)=>mul(x,y[i]));
     for(let i=0;i<m;i++){let a=0,c=0;for(let j=0;j<m;j++)if(i!==j){const d=den[B.ids[i]][B.ids[j]];a^=m0(d,w[j]);c^=m0(d,v[j])}
       ret[k][i]=mul(B.g[i],a)^mul(B.h[i],c)^mul(square(B.u[i]),y[i])}
   }return ret
 }
 function empty(){return {ids:[],g:[],h:[],u:[]}}
 function choosePivot(B){
   let p=B.u.findIndex(x=>x!==0);
   if(p>=0){
      const ip=inv(B.u[p]),d=square(ip);
      return {ids:[B.ids[p]],g:[mul(B.g[p],d)],h:[mul(B.h[p],d)],u:[ip]}
   }
   p=B.g.findIndex((g,i)=>g||B.h[i]);if(p<0)return empty();
   for(let j=0;j<B.ids.length;j++)if(j!==p){const b=entry(B,p,j);if(!b)continue;const ip=inv(b);
      return {ids:[B.ids[p],B.ids[j]],g:[mul(B.g[j],ip),mul(B.g[p],ip)],h:[mul(B.h[j],ip),mul(B.h[p],ip)],u:[0,0]}}
   return empty()
 }
 function split(B){
   const m=B.ids.length;
   let I=m<=2?choosePivot(B):invPrincipal(take(B,Array.from({length:dp[m].split},(_,i)=>i)));
   if(!I.ids.length)I=choosePivot(B);
   if(!I.ids.length)return {I};
   const ids=new Set(I.ids),pi=I.ids.map(id=>B.ids.indexOf(id)),ri=B.ids.map((_,i)=>i).filter(i=>!ids.has(B.ids[i])),P=take(B,pi),R=take(B,ri);
   if(!R.ids.length)return {I,P,R,pi,ri,S:R};
   const c=crossBatch(R,P,[I.g,I.h,I.u]);
   const S={ids:R.ids,g:addv(R.g,c[0]),h:addv(R.h,c[1]),u:addv(R.u,c[2])};
   return {I,P,R,pi,ri,S}
 }
 function invPrincipal(B){
   const m=B.ids.length;if(!m)return empty();
   const {I,P,R,S}=split(B);if(!I.ids.length||I.ids.length===m)return I;
   const J=invPrincipal(S);if(!J.ids.length)return I;
   const Q=take(R,J.ids.map(id=>R.ids.indexOf(id)));
   const y=I.ids.length===1?crossBatch(I,Q,[J.g,J.h,J.u]):mvBatch(I,crossBatch(P,Q,[J.g,J.h,J.u]));
   return {ids:I.ids.concat(J.ids),g:addv(I.g,y[0]).concat(J.g),h:addv(I.h,y[1]).concat(J.h),u:addv(I.u,y[2]).concat(J.u)}
 }
 function solvePrincipal(B,y){
   const m=B.ids.length;if(!m)return {x:[],rank:0};
   const {I,P,R,pi,ri,S}=split(B);
   if(!I.ids.length){if(y.some(Boolean))throw Error("inconsistent singular pencil");return {x:zero(m),rank:0}}
   const z=mvBatch(I,[pi.map(i=>y[i])])[0],x=zero(m);
   if(!R.ids.length){pi.forEach((i,j)=>x[i]=z[j]);return {x,rank:I.ids.length}}
   const br=addv(ri.map(i=>y[i]),crossBatch(R,P,[z])[0]),jr=solvePrincipal(S,br);
   const b=I.ids.length===1?crossBatch(I,R,[jr.x])[0]:mvBatch(I,crossBatch(P,R,[jr.x]))[0];
   pi.forEach((i,j)=>x[i]=z[j]^b[j]);ri.forEach((i,j)=>x[i]=jr.x[j]);return {x,rank:I.ids.length+jr.rank}
 }
 // Solve the single raw Hankel RHS and determine its exact rank in one elimination.
 // No separate factorization or inverse of the entire matrix.
 function solveK(y){
   const v=solvePrincipal(K,y);
   for(let i=0;i<n;i++){
      let z=0;for(let j=0;j<n;j++){
        const c=i===j?m0(K.u[i],K.u[i]):m0(m0(K.g[i],K.h[j])^m0(K.h[i],K.g[j]),den[i][j]);
        z^=m0(c,v.x[j])
      }if(z!==y[i])throw Error("inconsistent solve")
   }
   return v
 }
 const result={solveK,ch};factorCache.set(key,result);return result
}
function structuredRank(A){return factorH(A).r}
function makePencil(A,B){
 const n=A.length,{ch,solveK,solveH}=factorH(A);
 const {a,b,bIT,bVT,be}=ch;
 // H1 = H0 C_b^T + r e_last^T, hence the Cauchy chart is diagonal + rank 1.
 // This stores an operator generator, not a separately computed locator polynomial.
 const r=A.map((row,i)=>B[i][n-1]^dotFixed(row,b.P));
 const gen=solveK(linear(a.I,r));
 function x(v){
   const t=linear(bVT,v),c=v[n-1];
   return linear(bIT,t.map((z,i)=>m0(z,b.x[i])^mul(gen[i],c)))
 }
 function xt(v){
   const t=linear(b.I,v);
   let c=0;for(let i=0;i<n;i++)c^=mul(gen[i],t[i]);
   return linear(b.V,t.map((z,i)=>m0(z,b.x[i])^m0(c,be[i])))
 }
 return {x,xt,solveH}
}
function triangularConv(a,b){
 const n=a.length,m=2*n-1,{powers,L}=fixedBasis(m),out=zero(n);
 for(let t=0;t<m;t++){
   let v=mul(dotFixed(a,powers[t].slice(0,n)),dotFixed(b,powers[t].slice(0,n)));
   for(let i=0;i<n;i++)out[i]^=m0(v,L[t][i])
 }return out
}
function structuredInverse(A,solveH){
 // T=H*J is Toeplitz. B=T^-1=J*H^-1. Its shift commutator has rank <=2.
 const n=A.length,T=A.map(v=>v.slice().reverse()),rev=v=>v.slice().reverse(),e=zero(n);e[0]=1;
 const r=zero(n),c=zero(n);for(let j=0;j<n-1;j++)r[j]=T[0][j+1];for(let i=1;i<n;i++)c[i]=T[i-1][n-1];
 const g0=rev(solveH(e)),g1=rev(solveH(c)),h0=solveH(rev(r)),h1=rev(g0);
 const h0s=[0,...h0.slice(0,n-1)],h1s=[0,...h1.slice(0,n-1)];
 const upper=(h,y)=>rev(triangularConv(h,rev(y)));
 return y=>rev(addv(triangularConv(g0,addv(y,upper(h0s,y))),triangularConv(g1,upper(h1s,y))))
}
const dp=new Map();
function orbitWork(q){
 let seen=Array(q).fill(false);seen[0]=true;let squares=0,shifts=0;
 for(let j=1;j<q;j++)if(!seen[j]){
   const bits=(N/q*j).toString(2);squares+=bits.length;shifts+=bits.split("1").length-1;seen[j]=true;
   for(let k=2*j%q;!seen[k];k=2*k%q){seen[k]=true;squares++}
 }return [squares,shifts]
}
function exactPlan(w,qs,capacity){
 if(w<=1)return {cost:BigInt(w)*choose(capacity,w),q:null};
 if(!qs.length||w>capacity)throw Error("bad planning state");
 const key=[w,capacity,qs.join(",")].join(":");if(dp.has(key))return dp.get(key);
 const den=choose(capacity,w);let best=null;
 for(let q of qs){
   let [squares,shifts]=orbitWork(q);const mode=w>=16;
   let local=(mode?12:9)*w*w+squares*(mode?11*w-6:w*w)+shifts*w+2*(2*w-1)*(q-1);
   let C=BigInt(local)*den,rest=qs.filter(z=>z!==q),c=capacity/q;
   for(let k=0;k<=Math.min(w,c);k++){
     const weight=choose(capacity-c,w-k);if(!weight)continue;
     C+=BigInt(q)*weight*exactPlan(k,rest,c).cost;
   }
   if(!best||C<best.cost)best={cost:C,q};
 }
 dp.set(key,best);return best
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
   const v=size>=7?structuredRank(Array.from({length:size},(_,a)=>Array.from({length:size},(_,b)=>ss[i][a+b]))):rank(Array.from({length:size},(_,a)=>Array.from({length:size},(_,b)=>ss[i][a+b])));rankTests++;
   g[i]=size;lo[i]=Math.max(lo[i],v);
   if(size>=hi[i])hi[i]=v;
 }
}


let publicMask,maskSpectrum,phaseTerms=0,linearClosures=0,blockClosures=0,singleClosures=0;
function traceGF(x){let z=0;for(let i=0;i<12;i++){z^=x;x=m0(x,x)}if(z>1)throw Error("trace");return z}
const dualTable=new Uint16Array(4096);
for(let x=0;x<4096;x++){let v=0;for(let j=0;j<12;j++)v|=traceGF(m0(x,1<<j))<<j;dualTable[v]=x}
function fft(a,root){
 const n=a.length;if(n===1)return a.slice();let q=[3,5,7,13].find(p=>n%p===0);if(!q)throw Error("FFT factor");
 const m=n/q,sub=Array.from({length:q},(_,r)=>fft(Array.from({length:m},(_,k)=>a[r+q*k]),exp[(log[root]*q)%N]));
 const out=zero(n);let base=1;
 for(let j=0;j<n;j++){let c=1;for(let r=0;r<q;r++){out[j]^=m0(c,sub[r][j%m]);c=m0(c,base)}base=m0(base,root)}return out
}
function setMask(mask){
 publicMask=mask;const values=mask.map((v,i)=>m0(dualTable[v],exp[(N-i)%N]));maskSpectrum=fft(values,exp[N-1]);
 for(const i of [0,1,13,315,2047,4094]){let z=0;for(let j=N-1;j>=0;j--)z=m0(z,exp[i])^maskSpectrum[j];if(z!==values[i])throw Error("mask DFT")}
}
function localMask(offset,stride){
 let m=N/stride,ret=zero(m),c=exp[(offset*m)%N],z=1;
 for(let b=0;b<stride;b++){for(let j=0;j<m;j++)ret[j]^=m0(z,maskSpectrum[b*m+j]);z=m0(z,c)}return ret
}
function joinResidue(offset,stride,t,q){for(let k=0;k<q;k++)if((offset+stride*k)%q===t)return offset+stride*k;throw Error("CRT")}
function blockChoice(w,m){let best=1,cost=Infinity;for(let b=1;b<=m;b++){let j=Math.ceil(m/b),c=b*w+(j-1)*w*w+j*w;if(c<cost){cost=c;best=b}}return {b:best,cost}}
const phaseDP=new Map();
function phasePlan(w,qs,cap){
 if(w<=1||cap<=2*w)return {cost:BigInt(w)*choose(cap,w),q:null};
 if(w>cap||!qs.length)throw Error("planning state");const key=[w,cap,qs.join(",")].join(":");if(phaseDP.has(key))return phaseDP.get(key);
 const den=choose(cap,w);let best={cost:BigInt(6*w*w+blockChoice(w,cap).cost)*den,q:null};
 for(let q of qs){
   const [squares,shifts]=orbitWork(q),mode=w>=16,local=(mode?12:9)*w*w+squares*(mode?11*w-6:w*w)+shifts*w+2*(2*w-1)*(q-1);
   let sum=BigInt(local)*den,c=cap/q,rest=qs.filter(z=>z!==q);
   for(let k=0;k<=Math.min(w,c);k++){let weight=choose(cap-c,w-k);if(weight)sum+=BigInt(q)*weight*(c<=2*w?BigInt(k)*choose(c,k):phasePlan(k,rest,c).cost)}
   if(sum<best.cost)best={cost:sum,q};
 }phaseDP.set(key,best);return best
}
function phaseBlock(s,w,op,offset,stride){
 stage="block_transport";const coeff=localMask(offset,stride),m=coeff.length,{b}=blockChoice(w,m);
 const e0=zero(w);e0[0]=1;const powers=[e0];
 for(let i=1;i<=b+w-1;i++){if(i<w){let e=zero(w);e[i]=1;powers.push(e)}else powers.push(op.x(powers[i-1]))}
 const T=powers.slice(b,b+w);let y=s.slice(0,w),phase=0;
 for(let j=0;j<m;j+=b){
   const p=zero(w);for(let i=0;i<b&&j+i<m;i++)scaleadd(p,powers[i],coeff[j+i]);
   let z=0;for(let i=0;i<w;i++){z^=m0(p[i],y[i]);phaseTerms++}phase^=traceGF(z);
   if(j+b<m)y=mv(T,y)
 }blockClosures++;return phase
}
function linearPhase(s,offset,stride){const c=localMask(offset,stride);if(c.length>s.length)throw Error("linear closure size");let z=0;for(let i=0;i<c.length;i++)z^=m0(c[i],s[i]);linearClosures++;return traceGF(z)}
function onePhase(s){stage="singleton";if(!s[0]||!s[1])throw Error("rank-one amplitude");const x=mul(s[1],inv(s[0])),e=mul(s[0],inv(x));singleClosures++;return parity(publicMask[log[x]]&e)}


function pad(a,n){return Array.from({length:n},(_,i)=>a[i]||0)}
function rangeProduct(A,B,l,h){
 const out=zero(Math.max(0,h-l));if(h<=l||!A.length||!B.length)return out;
 // Only coefficients in [l,h) are observed. Discard provably irrelevant end intervals.
 let a0=Math.max(0,l-B.length+1),b0=Math.max(0,l-A.length+1);
 let a=A.slice(a0,Math.min(A.length,h-b0)),b=B.slice(b0,Math.min(B.length,h-a0)),off=a0+b0;
 if(!a.length||!b.length)return out;
 let n=a.length+b.length-1;
 let pairs=0;for(let i=0;i<a.length;i++)pairs+=Math.max(0,Math.min(b.length,h-off-i)-Math.max(0,l-off-i));
 if(pairs<=n){
   for(let i=0;i<a.length;i++)for(let j=Math.max(0,l-off-i);j<Math.min(b.length,h-off-i);j++)out[i+j+off-l]^=mul(a[i],b[j]);
   return out
 }
 const {powers,L}=fixedBasis(n);
 for(let t=0;t<n;t++){
   let v=mul(dotFixed(a,powers[t].slice(0,a.length)),dotFixed(b,powers[t].slice(0,b.length)));
   for(let k=Math.max(l,off);k<Math.min(h,off+n);k++)out[k-l]^=m0(v,L[t][k-off]);
 }return out
}
function seriesInv(D,L){
 if(D[0]!==1)throw Error("not monic reversed");
 let g=[1];while(g.length<L){
   const old=g.length,m=Math.min(2*old,L),sq=g.map(v=>{stat().sq++;return m0(v,v)});
   for(let b=0;b<2;b++){
     const sub=D.filter((_,i)=>i%2===b);
     const lo=Math.max(0,Math.ceil((old-b)/2)),hi=Math.max(0,Math.ceil((m-b)/2));
     const a=rangeProduct(sub,sq,lo,hi);
     for(let j=lo;j<hi;j++)g[2*j+b]=a[j-lo];
   }
   if(g.length!==m)throw Error("reciprocal length");
 }return g
}
function quotient(D,G){
 const w=D.length-1,F=D.slice().reverse(),rev=a=>a.slice().reverse();
 const one=zero(w);one[0]=1;
 function rem(a){
   if(a.length<=w)return pad(a,w);
   let k=a.length-w;
   const q=rev(rangeProduct(rev(a.slice(w)),G.slice(0,k),0,k));
   return addv(pad(a,w),rangeProduct(q,F.slice(0,w),0,w))
 }
 function square(a){
   const b=zero(2*w-1);for(let i=0;i<w;i++){stat().sq++;b[2*i]=m0(a[i],a[i])}return rem(b);
 }
 function product(a,b){return rem(rangeProduct(a,b,0,2*w-1))}
 function timesX(a){const t=a[w-1],b=[0,...a.slice(0,w-1)];for(let i=0;i<w;i++)b[i]^=mul(t,F[i]);return b}
 function powerX(k){
   let a=one,e=0;
   for(const bit of k.toString(2)){
     let e1=2*e;
     if(e1<w){a=zero(w);a[e1]=1}else a=square(a);
     e=e1;
     if(bit==="1"){e++;if(e<w){a=zero(w);a[e]=1}else a=timesX(a)}
   }return a
 }
 return {one,square,product,powerX}
}
function labelsOfOrder(q,d){
 const out=[];for(let j=0;j<q;j++){
   let v=0;for(let c=1;c<=d;c++)if(d%c===0&&q/c===Math.floor(q/c)&&j%(q/c)===0)v+=mu(d/c);
   if(v!==+(q/gcd(q,j)===d))throw Error("order Mobius");
   if(v)out.push(j)
 }return out
}
const divisorPlans=new Map();
function divisorPlan(w,cap){
 const key=w+":"+cap;if(divisorPlans.has(key))return divisorPlans.get(key);
 let best=null;
 for(let m=1;m<=cap;m++)if(cap%m===0&&m>=w&&m<=Math.max(4*w,650)){
   const q=cap/m;
   // Static arithmetic proxy: two parity products per reciprocal level, one short numerator
   // product, one modular square per exponent inside a doubling orbit; each new orbit one product.
   let ext=m+w-1,n=1,c=0;while(n<Math.max(w,ext)){const h=Math.min(2*n,Math.max(w,ext));c+=Math.min(h+n,h+2*w);n=h}
   c+=w+(ext+w-1);
   let e=0,ms=0,sh=0;
   for(const b of m.toString(2)){e*=2;if(e>=w)ms++;if(b==="1"){e++;if(e>=w)sh++}}
   let seen=Array(q).fill(false);seen[0]=true;let orbits=0;
   for(let j=1;j<q;j++)if(!seen[j]){orbits++;for(let k=j;!seen[k];k=2*k%q)seen[k]=true}
   const cost=c+(ms+Math.max(0,q-1-orbits))*(4*w-6)+Math.max(0,orbits-1)*(6*w-7)+sh*w;
   if(!best||cost<best.cost)best={m,q,cost,orbits}
 }
 if(!best)best={m:cap,q:1,cost:cap*4+w,orbits:0};
 divisorPlans.set(key,best);return best
}
let directDivisorStats=[];
function phaseDivisor(s,w,op,offset,stride,forceM=null){
 const cap=N/stride;
 if(cap<=s.length)return linearPhase(s,offset,stride);
 const coeff=localMask(offset,stride),plan=forceM?{m:forceM,q:cap/forceM}:divisorPlan(w,cap),{m,q}=plan;
 if(cap%m)throw Error("bad divisor");
 const begin=Object.values(cnt).reduce((v,x)=>v+x.mul,0);
 stage="annihilator_equivalent";const v=zero(w);v[w-1]=1;const g=op.x(v),D=[1,...g.slice().reverse()];
 stage="series";const G=seriesInv(D,Math.max(w,m+w-1)),P=rangeProduct(D,s.slice(0,w),0,w),ext=rangeProduct(P,G,0,m+w-1);
 if(!same(ext.slice(0,Math.min(s.length,ext.length)),s.slice(0,Math.min(s.length,ext.length))))throw Error("weighted moment extension");
 const ring=quotient(D,G);let phase=0,cache=Array(q).fill(null);cache[0]=ring.one;
 stage="character_power";
 if(q>1){
   const c=exp[(N-(offset*m)%N)%N];
   cache[1]=ring.powerX(m).map(x=>m0(x,c));
   function orbit(j){for(let k=j;;){let l=2*k%q;if(cache[l]!==null)break;cache[l]=ring.square(cache[k]);k=l}}
   orbit(1);
   for(let j=1;j<q;j++)if(cache[j]===null){
     let pair=null;for(let k=1;k<q&&!pair;k++)if(cache[k]&&cache[(j-k+q)%q])pair=[k,(j-k+q)%q];
     if(!pair)throw Error("orbit addition");cache[j]=ring.product(cache[pair[0]],cache[pair[1]]);orbit(j)
   }
 }
 // Sum the exact-order character blocks via integer Mobius on the exponent group.
 // No per-coset rank estimates or individual roots are used in this contraction.
 let used=0;
 for(let d=1;d<=q;d++)if(q%d===0){
   const labels=labelsOfOrder(q,d);let subphase=0;
   for(const j of labels){
     const c=exp[(offset*m*j)%N],h=cache[j],b=zero(w);
     for(let i=0;i<w;i++)for(let k=0;k<m;k++)b[i]^=m0(m0(coeff[m*j+k],c),ext[k+i]);
     let z=0;for(let i=0;i<w;i++){z^=m0(h[i],b[i]);phaseTerms++}subphase^=traceGF(z);used++;
   }
   phase^=subphase
 }
 if(used!==q)throw Error("divisor coverage");
 directDivisorStats.push({w,cap,m,q,products:Object.values(cnt).reduce((v,x)=>v+x.mul,0)-begin});
 blockClosures++;return phase
}



const orderCache=new Map();
function orderPartition(q){
 if(orderCache.has(q))return orderCache.get(q);
 const ds=[];for(let d=1;d<=q;d++)if(q%d===0)ds.push(d);
 const p=ds.map(d=>({d,labels:[]}));
 for(let j=0;j<q;j++){
   let found=0;for(let t=0;t<ds.length;t++){const d=ds[t];let v=0;
      for(const c of ds){if(c>d)break;if(d%c===0&&j%(q/c)===0)v+=mu(d/c)}
      if(v){if(v!==1||q/gcd(q,j)!==d)throw Error("Mobius order");p[t].labels.push(j);found++}
   }if(found!==1)throw Error("order partition");
 }orderCache.set(q,p);return p;
}

let radixStats=[];
function multiplySparse(A,D,stride){
 // Frobenius stride is a power of two, so each output residue can be produced
 // from a separate short product. Compare this exact rank with full interpolation.
 const outLen=A.length+stride*(D.length-1),fullLen=outLen;
 const residueCost=Array.from({length:stride},(_,r)=>Math.max(0,Math.ceil((A.length-r)/stride))).reduce((z,n)=>z+(n?Math.min(n*D.length,n+D.length-1):0),0);
 const B=D.map(x=>{let y=x;for(let j=1;j<stride;j*=2){stat().sq++;y=m0(y,y)}return y});
 if(residueCost>=fullLen){const sparse=zero(stride*(D.length-1)+1);for(let i=0;i<B.length;i++)sparse[i*stride]=B[i];return rangeProduct(A,sparse,0,outLen)}
 const out=zero(outLen);
 for(let r=0;r<stride;r++){
    const a=A.filter((_,i)=>i%stride===r);
    if(!a.length)continue;
    const x=rangeProduct(a,B,0,a.length+B.length-1);for(let j=0;j<x.length;j++)out[r+j*stride]=x[j];
 }return out
}
function chooseRadix(w,cap){
 // Choose a Frobenius stride from public lengths, no test-dependent selector.
 let best=null;
 for(const B of [2,4,8,16,32,64]){
    let l=w,c=0;
    for(let b=1;b<B;b*=2){
      const len=l+b*w;
      const split=Array.from({length:b},(_,r)=>Math.max(0,Math.ceil((l-r)/b))).reduce((z,n)=>z+(n?Math.min(n*(w+1),n+w):0),0);
      c+=Math.min(len,split);l=len
    }
    let n=1,target=Math.ceil(cap/B);
    while(n<target){
      const h=Math.min(2*n,target);
      for(let r=0;r<2;r++){
        let lo=Math.max(0,Math.ceil((n-r)/2)),hi=Math.max(0,Math.ceil((h-r)/2)),a=Math.floor((w-r)/2)+1;
        let start=Math.max(0,lo-a+1),end=Math.min(n,hi);
        const nb=Math.max(0,end-start),na=Math.min(a,hi);
        c+=Math.min(Math.max(0,na+nb-1),na*nb)
      }n=h
    }
    c+=2*w; // numerator cost
    if(!best||c<best.cost)best={B,cost:c,lengths:[l,target]};
 }
 return best
}
function radixPhase(s,w,op,offset,stride){
 const cap=N/stride,coeff=localMask(offset,stride),plan=chooseRadix(w,cap),B=plan.B;
 stage="annihilator_equivalent";const v=zero(w);v[w-1]=1;const g=op.x(v),D=[1,...g.slice().reverse()];
 stage="radix_numerator";const P=rangeProduct(D,s.slice(0,w),0,w);
 let A=P;
 for(let b=1;b<B;b*=2)A=multiplySparse(A,D,b);
 stage="radix_reciprocal";const G=seriesInv(D,Math.ceil(cap/B));
 const Gb=G.map(v=>{let y=v;for(let j=1;j<B;j*=2){stat().sq++;y=m0(y,y)}return y});
 // Use exact divisor/Mobius decomposition of the frequency index in the group cap.
 // For the phase all frequency indices are needed; this ordering avoids support decoding,
 // not an assertion that the order partition by itself reduces arithmetic.
 let phase=0;
 for(const {d,labels} of orderPartition(cap)){
   // Instead of forming a long S sequence, pull the public mask through the
   // exact-order projector (all coefficients are classical).
   let block=0;
   // Group contribution to A_i G_j is a public bilinear coefficient, no field multiply gates here.
   for(let k of labels){
      let z=0;
      for(let j=Math.max(0,Math.ceil((k-A.length+1)/B));j<Math.min(Gb.length,Math.floor(k/B)+1);j++)z^=m0(A[k-B*j],Gb[j]);
      block^=m0(coeff[k],z);
   }phase^=traceGF(block)
 }
 // Compare with the fused bilinear contraction (the deployable representation, not the
 // quadratic number of CPU reference products above). Its coefficients are fixed by the mask.
 let verify=0;
 for(let j=0;j<Gb.length;j++){
   let q=0;for(let i=0;i<A.length&&i+B*j<cap;i++)q^=m0(coeff[i+B*j],A[i]);
   verify^=m0(q,Gb[j]);phaseTerms++
 }
 if(traceGF(verify)!==phase)throw Error("radix phase contraction");
 radixStats.push({w,cap,B,words:A.length+G.length,phaseTerms:Gb.length});
 return phase
}


let orderStats=[],policyMode=mode;
function trimPoly(a){let n=a.length;while(n&&a[n-1]===0)n--;return a.slice(0,n)}
function monic(a){a=trimPoly(a);if(!a.length)return a;const v=a[a.length-1];if(v===1)return a;const z=inv(v);return a.map((x,i)=>i===a.length-1?1:mul(x,z))}
function polyQR(A,B){
 let a=trimPoly(A),b=trimPoly(B);if(!b.length)throw Error("poly div zero");
 const n=a.length-b.length+1;if(n<=0)return {q:[],r:a};
 const lead=b[b.length-1];
 // Newton division only for sufficiently wide quotient and divisor.
 if(n>=5&&b.length>=5){
    const z=lead===1?1:inv(lead),v=b.slice().reverse().map((x,i)=>i===0?1:lead===1?x:mul(x,z));
    const g=seriesInv(v,n),t=rangeProduct(a.slice().reverse().slice(0,n),g,0,n);
    const q=t.reverse().map(x=>lead===1?x:mul(x,z));
    const p=rangeProduct(q,b,0,b.length-1);
    return {q:trimPoly(q),r:trimPoly(addv(p,pad(a,b.length-1)))}
 }
 let q=zero(n);const z=lead===1?1:inv(lead);
 for(let i=n-1;i>=0;i--){
    const f=lead===1?a[i+b.length-1]:mul(a[i+b.length-1],z);q[i]=f;
    for(let j=0;j<b.length-1;j++)a[i+j]^=mul(f,b[j]);
 }return {q:trimPoly(q),r:trimPoly(a.slice(0,b.length-1))}
}
function gcdPoly(A,B){
 let a=trimPoly(A),b=trimPoly(B);
 while(b.length){const q=polyQR(a,b);a=b;b=q.r}
 return monic(a)
}
function bareRadix(s,F,cap){
 const w=F.length-1,D=F.slice().reverse(),coeff=localMask(0,N/cap),plan=chooseRadix(w,cap),B=plan.B;
 if(!s.some(Boolean))return 0;
 if(w===1){
   if(!s[0]||!s[1])throw Error("degree1 invalid");
   return onePhase(s)
 }
 // If the period fits the supplied moments, this is a public linear phase exactly.
 if(cap<=s.length)return linearPhase(s,0,N/cap);
 stage="radix_numerator";let A=rangeProduct(D,s.slice(0,w),0,w);
 for(let b=1;b<B;b*=2)A=multiplySparse(A,D,b);
 stage="radix_reciprocal";const G=seriesInv(D,Math.ceil(cap/B));
 const Gb=G.map(v=>{let y=v;for(let j=1;j<B;j*=2){stat().sq++;y=m0(y,y)}return y});
 let phase=0;
 for(let j=0;j<Gb.length;j++){
   let c=0;for(let i=0;i<A.length&&i+B*j<cap;i++)c^=m0(coeff[i+B*j],A[i]);
   phase^=m0(c,Gb[j]);phaseTerms++
 }
 radixStats.push({w,cap,B,words:A.length+G.length,phaseTerms:Gb.length});
 return traceGF(phase)
}
function geomProject(ring,h,p,w){
 // Divide-and-conquer geometric sum using (1+x^m)S_m; p odd, no division.
 function rec(n){
   if(n===1)return {pow:h,s:ring.one};
   const m=n>>1,z=rec(m),u=ring.square(z.pow);
   const s=addv(z.s,ring.product(z.s,z.pow));
   if(n%2)return {pow:ring.product(u,h),s:addv(s,u)};
   return {pow:u,s}
 }
 if(p===3)return addv(addv(ring.one,h),ring.square(h));
 if(p===5){let h2=ring.square(h),h4=ring.square(h2);return addv(addv(addv(addv(ring.one,h),h2),ring.product(h,h2)),h4)}
 if(p===7){let h2=ring.square(h),h4=ring.square(h2);return addv(ring.one,ring.product(ring.product(addv(ring.one,h),addv(ring.one,h2)),addv(ring.one,h4)))}
 return rec(p).s
}
// Exact hypergeometric occupancy policy. Rank of a padded locator is an upper-bound
// proxy, not the true support count. Prediction controls only whether to split.
function orderCapacity(cap,excluded){let m=cap;for(const p of excluded)m=m/p*(p-1);return m}
function closeCost(w,cap){return w<=1?2:w>=cap?0:chooseRadix(w,cap).cost}
const orderDP=new Map();
function chooseOrderSplit(w,cap,excluded){
 const available=orderCapacity(cap,excluded),ww=Math.min(w,available),key=[ww,cap,excluded.slice().sort().join(",")].join(":");
 if(orderDP.has(key))return orderDP.get(key);
 let den=choose(available,ww),best={p:null,cost:BigInt(Math.ceil(closeCost(ww,cap)))*den};
 if(ww<=1||cap<=2*ww){orderDP.set(key,best);return best}
 for(const p of [3,5,7,13])if(cap%p===0&&!excluded.includes(p)){
    const small=available/p,big=available-small;
    // Conservative arithmetic proxy for powering, gcd and exact moment projection.
    const e=cap/p;let bits=e.toString(2),nl=Math.max(0,bits.length-Math.floor(Math.log2(ww))-1);
    const local=(4*ww-6)*(nl+Math.ceil(Math.log2(p)))+3*ww*ww/2+8*ww;
    let z=BigInt(Math.ceil(local))*den;
    for(let k=0;k<=ww;k++){
      const x=choose(small,k),y=choose(big,ww-k);if(!x||!y)continue;
      z+=chooseOrderSplit(k,cap/p,excluded).cost*y+chooseOrderSplit(ww-k,cap,[...excluded,p]).cost*x
    }if(z<best.cost)best={p,cost:z}
 }
 orderDP.set(key,best);return best
}
function exactOrderPhase(s,F,cap,excluded=[],depth=0){
 const w=F.length-1;if(!s.some(Boolean))return 0;
 if(w<2||cap<=s.length)return bareRadix(s,F,cap);
 let p=chooseOrderSplit(w,cap,excluded).p;
 if(depth===0&&policyMode!=="adaptive")p=+policyMode||null;
 if(!p)return bareRadix(s,F,cap);
 if(cap%p||excluded.includes(p))throw Error("order split state");
 stage="order_projector";
 const D=F.slice().reverse(),G=seriesInv(D,Math.max(3*w-1,w)),ring=quotient(D,G),h=ring.powerX(cap/p);
 const E=geomProject(ring,h,p,w);
 stage="order_gcd";
 const q=h.slice();q[0]^=1;const FB=gcdPoly(F,q),div=polyQR(F,FB);
 if(div.r.length)throw Error("factor not exact");const FC=monic(div.q);
 // h+1 gcd selects exact subgroup, even for nonminimal annihilator: every true
 // root is represented in its corresponding child, and no phase is assigned to spurious roots.
 const wb=FB.length-1,wc=FC.length-1;
 if(wb+wc!==w)throw Error("factor degrees");
 stage="order_moment";
 const P=rangeProduct(D,s.slice(0,w),0,w),ext=rangeProduct(P,G,0,3*w-1);
 const projected=rangeProduct(E.slice().reverse(),ext,w-1,3*w-1);
 const sb=projected.slice(0,2*wb),sc=addv(projected,s.slice(0,2*w)).slice(0,2*wc);
 orderStats.push({w,cap,p,wb,wc,depth});
 // Integer Möbius on the p-power divisor step: the complement is F_cap - F_cap/p.
 return (wb?exactOrderPhase(sb,FB,cap/p,excluded,depth+1):0)^(wc?exactOrderPhase(sc,FC,cap,[...excluded,p],depth+1):0)
}

function decode(s,remaining=[13,9,7,5],capacity=N,certifiedRank=null,offset=0,stride=1){
  nodes++;
  if(!s.some(Boolean))return 0;
  const m=s.length>>1;
  stage="joint_rank_solve";
  const A=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>s[i+j]));
  const B=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>s[i+j+1]));
  const {ch,solveK}=factorH(A),{a,b,bIT,bVT,be}=ch;
  const r=A.map((row,i)=>B[i][m-1]^dotFixed(row,b.P));
  const solved=solveK(linear(a.I,r));rankTests++;
  if(solved.rank===1)return onePhase(s);
  if(solved.rank<1||solved.rank>m)throw Error("rank");
  const gen=solved.x;
  function x(v){
    const t=linear(bVT,v),c=v[m-1];
    return linear(bIT,t.map((z,i)=>m0(z,b.x[i])^mul(gen[i],c)))
  }
  stage="annihilator_equivalent";const v=zero(m);v[m-1]=1;const g=x(v),F=g.concat(1);return exactOrderPhase(s,F,N)
}
 let state=0x6e624eb7;function rnd(n){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%n}
 function parity(a){let z=0;while(a){z^=1;a&=a-1}return z}
 function test(w,kind){
   const pool=Array.from({length:N},(_,i)=>i).filter(i=>kind===1?i%13===7:kind===2?gcd(i,N)===1:kind===3?i>=33:true);
   const e=[];for(let j=0;j<w;j++){let k=j+rnd(pool.length-j);[pool[j],pool[k]]=[pool[k],pool[j]];e.push([pool[j],1+rnd(N)])}
   const mask=Array.from({length:N},()=>rnd(4096)),s=zero(70);
   function moments(e){const y=zero(70);for(const [pos,v] of e){let z=m0(v,exp[pos]);for(let k=0;k<70;k++){y[k]^=z;z=m0(z,exp[pos])}}return y}
   const raw=moments(e);stage="";cnt={};nodes=0;splitChoices=[];rankTests=0;factorCache=new Map();setMask(mask);directDivisorStats=[];radixStats=[];orderStats=[];phaseTerms=0;linearClosures=0;blockClosures=0;singleClosures=0;

   const got=decode(raw),want=e.reduce((z,[i,v])=>z^parity(mask[i]&v),0);
   if(got!==want)throw Error("phase mismatch w="+w+" kind="+kind+" got="+got+" want="+want);
   return {w,kind,phase:got,counts:cnt,total:Object.values(cnt).reduce((a,v)=>a+v.mul,0),inversions:Object.values(cnt).reduce((a,v)=>a+v.inv,0),phaseTerms,linearClosures,blockClosures,singleClosures,nodes,rankTests,choices:splitChoices,directDivisorStats,radixStats,orderStats}

 }
 const records=[];for(let w=0;w<=35;w++)for(let kind=0;kind<4;kind++)records.push(test(w,kind));
 return {algorithm:"joint raw rank solve / exact prime-divisor support projector / Mobius complement / radix phase",mode,tests:records.length,errors:0,mean:records.reduce((a,b)=>a+b.total,0)/records.length,weight35:records.filter(v=>v.w===35),records};
}






















console.log(JSON.stringify(directAudit(process.argv[2]||'adaptive'),null,2));
