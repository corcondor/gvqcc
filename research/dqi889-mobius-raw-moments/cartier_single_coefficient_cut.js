// SPDX-License-Identifier: MIT
// Research only; inspired by Cartier extraction in OpenAI, VP and VNP are different (2026-11-23), section 5.
function auditCartierCut(){
 const N=4095,W=35,exp=new Uint16Array(2*N),log=new Int32Array(4096);log.fill(-1);let x=1;
 for(let j=0;j<N;j++){if(log[x]>=0)throw Error("field");exp[j]=exp[j+N]=x;log[x]=j;x<<=1;if(x&4096)x^=0x1053}
 const mul=(a,b)=>a&&b?exp[log[a]+log[b]]:0;
 const sq=a=>a?exp[(2*log[a])%N]:0;
 const sqrt=a=>a?exp[(2048*log[a])%N]:0;
 const tr=a=>{let t=0;for(let i=0;i<12;i++){t^=a;a=sq(a)}if(t>1)throw Error("trace");return t};
 let state=0xa5c2104f;function rnd(n){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%n}
 function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
 const records=[];
 for(let w=0;w<=W;w++)for(let kind=0;kind<4;kind++){
  const pool=Array.from({length:N},(_,i)=>i).filter(i=>kind===1?i%13===7:kind===2?gcd(i,N)===1:kind===3?i>=33:true);
  const roots=[],a=[];
  for(let j=0;j<w;j++){let k=j+rnd(pool.length-j);[pool[j],pool[k]]=[pool[k],pool[j]];roots.push(exp[pool[j]]);a.push(1+rnd(N))}
  let D=[1];for(const r of [...roots,...Array(W-w).fill(1)]){let p=Array(D.length+1).fill(0);for(let i=0;i<D.length;i++){p[i]^=D[i];p[i+1]^=mul(r,D[i])}D=p}
  const s=Array(W).fill(0);
  for(let j=0;j<w;j++){let u=a[j];for(let k=0;k<W;k++){s[k]^=u;u=mul(u,roots[j])}}
  const P=Array(W).fill(0);for(let i=0;i<W;i++)for(let j=0;j<=i;j++)P[i]^=mul(D[j],s[i-j]);
  const C=Array.from({length:N},()=>rnd(4096));
  let ref=0;for(let j=0;j<w;j++){let v=0;for(let k=N-1;k>=0;k--)v=mul(v,roots[j])^C[k];ref^=mul(a[j],v)}
  let n=N-1,u=Array(N).fill(0);
  for(let i=0;i<N;i++)for(let j=0;j<W&&i+j<N;j++)u[i+j]^=mul(C[N-1-i],P[j]);
  const stages=[];
  for(let k=0;k<12;k++){
   const b=n&1,nn=n>>1,v=Array(nn+1).fill(0);let nonconstant=0;
   for(let i=0;i<u.length;i++)for(let j=b^(i&1);j<D.length&&i+j<=n;j+=2){v[(i+j-b)>>1]^=mul(u[i],D[j]);if(j)nonconstant++}
   u=v.map(sqrt);n=nn;stages.push({step:k+1,bit:b,out_words:u.length,nonconstant_pairs:nonconstant});
  }
  if(n!==0||tr(u[0])!==tr(ref))throw Error("truncated phase mismatch w="+w);
  records.push({w,kind,phase:tr(ref),stages});
 }
 const stages=records[0].stages,tail=stages.slice(7).map((s,i)=>{
   const L=s.out_words;
   const rank=Math.min(L*(L+1)/2,2*L-1)+(L>1?Math.min(L*(L-1)/2,2*L-3):0);
   return {...s,parity_interpolation_product_model:rank,phase_only_last_step_products:i===4?0:rank}
 });
 return {status:"NOT_ADOPTED",tests:records.length,phase_errors:0,seed:"0xa5c2104f",index:N-1,degree:W,stages,tail,cut:{completed_steps:7,retained_numerator_words:32,denominator_words:35,data_bits:804,tail_model_products:tail.reduce((s,x)=>s+x.phase_only_last_step_products,0)},scope:"Supplied padded annihilator and numerator; public mask spectrum; CPU exact phase only. Product model excludes reversible allocation, inverse operations, controls and initial seven stages. No KMB, Native, Lean or official evaluation."}
}
console.log(JSON.stringify(auditCartierCut(),null,2));
