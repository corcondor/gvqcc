// Exact CPU reference only. Run: node protected_chart_reference.js
function protectedChartAudit(){
 const q=4096,n=35,ex=[],lg=Array(q).fill(-1);let z=1;
 for(let i=0;i<4095;i++){ex[i]=ex[i+4095]=z;lg[z]=i;z<<=1;if(z&4096)z^=0x1053}
 const m=(a,b)=>a&&b?ex[lg[a]+lg[b]]:0,iv=a=>{if(!a)throw Error("zero");return ex[4095-lg[a]]},p=(a,k)=>a?ex[(lg[a]*k%4095+4095)%4095]:+(k===0),xor=a=>a.reduce((u,v)=>u^v,0),ck=(x,s)=>{if(!x)throw Error(s)};
 const eq=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
 const mul=(A,B)=>{let C=Array(A.length+B.length-1).fill(0);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]^=m(A[i],B[j]);return C};
 const ev=(A,x)=>A.reduceRight((v,c)=>m(v,x)^c,0);
 const xs=Array.from({length:n},(_,i)=>ex[117*i]),ys=xs.map(x=>m(2,x)),a=1,b=ex[35];
 const evaluate=(A,points)=>points.map(x=>ev(A,x));
 const interpolate=(t,points)=>Array.from({length:n},(_,k)=>xor(t.map((v,i)=>m(v,p(points[i],-k)))));
 function charts(S){
  let U=S.slice(0,35).reverse(),W=S.slice(35).reverse(),tA=evaluate(U.map((v,i)=>m(b,v)^W[i]),xs),tB=evaluate(U.map((v,i)=>m(a,v)^W[i]),ys);
  let WA=interpolate(tA,xs).map((v,i)=>v^m(b,U[i])),WB=interpolate(tB,ys).map((v,i)=>v^m(a,U[i]));
  ck(eq(W,WA)&&eq(W,WB),"restore W");
  ck(eq(tB,evaluate(interpolate(tA,xs).map((v,i)=>v^m(a^b,U[i])),ys)),"A→B");
  ck(eq(tA,evaluate(interpolate(tB,ys).map((v,i)=>v^m(a^b,U[i])),xs)),"B→A");
  return U;
 }
 for(let k=0;k<70;k++)charts(Array.from({length:70},(_,i)=>+(i===k)));
 let state=2026121119>>>0;const rand=k=>{state^=state<<13;state^=state>>>17;state^=state<<5;return(state>>>0)%k};
 let cases=0,collisions=0,forced=0;
 for(let w=0;w<=35;w++)for(let mode=0;mode<8;mode++){
   let roots=[];while(roots.length<w){let x=(mode%4>=2)?xs.concat(ys)[rand(70)]:1+rand(4095);if(!roots.includes(x))roots.push(x)}
   let P=[1];for(const x of roots)P=mul(P,[x,1]);
   let S=Array(70).fill(0),N=Array(w).fill(0);
   for(const x of roots){let d=1,Q=[1];for(const y of roots)if(x!==y){d=m(d,x^y);Q=mul(Q,[y,1])}let e=mode>=4?iv(m(x,d)):1+rand(4095),v=m(e,x);
      for(let j=0;j<w;j++)N[j]^=m(v,Q[j]);for(let k=0;k<70;k++){S[k]^=v;v=m(v,x)}}
   const U=charts(S);
   let N2=mul(P,U).slice(35);ck(eq(N2,N),"high product numerator");
   let restored=S.slice(0,35);for(let k=35;k<70;k++)restored.push(xor(Array.from({length:w},(_,j)=>m(P[j],restored[k-w+j]))));
   ck(eq(restored,S),"protected 35-word raw moment restore");
   if(w&&mode>=4){ck(S.slice(0,w-1).every(v=>!v)&&S[w-1]===1,"valuation");forced++}
   if(roots.some(x=>xs.includes(x)||ys.includes(x)))collisions++;cases++;
 }
 return {basis_roundtrips:70,cases,errors:0,forced_valuation_cases:forced,coset_collision_cases:collisions,protected_words:35,rotating_words:35,data_qubits:840,constant_linear_chart_paid_by_construction:0,scope:"Exact CPU checks and mathematical linear-map resource statement; no emitted KMB. In-place nonlinear locator solver not implemented. P is canonical minimal true locator; physical fixed-degree padding and profile control remain unresolved."};
}
console.log(JSON.stringify(protectedChartAudit(),null,2));
