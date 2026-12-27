function benchmark(){
  const assert=(v,s)=>{if(!v)throw Error(s)};
  const rank=(rows)=>{let piv=new Map();for(let x of rows){while(x){let p=31-Math.clz32(x);if(piv.has(p))x^=piv.get(p);else{piv.set(p,x);break}}}return piv.size};
  const tt=(f)=>{let r=0;for(let x=0;x<8;x++)r|=(f(x&1,(x>>1)&1,(x>>2)&1)&1)<<x;return r};
  let aff=[tt(()=>1),tt(a=>a),tt((a,b)=>b),tt((a,b,c)=>c)];
  let fs=[tt((a,b,c)=>(a&b)^(a&c)),tt((a,b,c)=>(a&b)^(b&c)),tt((a,b,c)=>(a&c)^(b&c))];
  let quotientRank=rank([...aff,...fs])-rank(aff);
  let mismatches=0;for(let x=0;x<8;x++)for(let m=0;m<8;m++){let a=x&1,b=(x>>1)&1,c=(x>>2)&1;let f=[(a&b)^(a&c),(a&b)^(b&c),(a&c)^(b&c)],g=[a&(b^c),b&(a^c)];g.push(g[0]^g[1]);let p=h=>h.reduce((v,z,j)=>v^(((m>>j)&1)&z),0);if(f.some((z,j)=>z!==g[j])||p(f)!==p(g))mismatches++}
  assert(quotientRank===2&&mismatches===0,"joint Boolean output");
  function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=19}return r}
  const W=[1];for(let i=1;i<=15;i++)W.push(mul(W[i-1],2));assert(W[15]===1&&new Set(W.slice(0,15)).size===15,"primitive");
  const K=[0,5,10,1,6,11],ks=[...new Set(K.map(k=>k%5))];
  function direct(v){let count={nonidentity_scalar:0,add:0};let values=K.map(k=>{let r=0;for(let n=0;n<15;n++){let c=W[(k*n)%15];if(c!==1)count.nonidentity_scalar++;if(n)count.add++;r^=mul(c,v[n])}return r});return {count,values}}
  function pruned(v){let count={nonidentity_scalar:0,add:0},U={};const term=(c,v)=>{if(c!==1)count.nonidentity_scalar++;return mul(c,v)};for(let k0 of ks)for(let n0=0;n0<3;n0++){let r=0;for(let n1=0;n1<5;n1++){if(n1)count.add++;r^=term(W[(3*k0*n1)%15],v[3*n1+n0])}U[k0+":"+n0]=r}let values=K.map(k=>{let r=0;for(let n0=0;n0<3;n0++){if(n0)count.add++;r^=term(W[(k*n0)%15],U[k%5+":"+n0])}return r});return {count,values}}
  let fourierBad=0;for(let i=0;i<15;i++)for(let a=0;a<16;a++){let v=Array(15).fill(0);v[i]=a;if(direct(v).values.some((x,j)=>x!==pruned(v).values[j]))fourierBad++}assert(!fourierBad,"Fourier projection");
  let modBad=0,fullBad=0,maxErr=0,minVal=Infinity;for(let a=0;a<16;a++)for(let b=0;b<16;b++){let z=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i+j<4)z+=(((a>>i)&1)&((b>>j)&1))<<(i+j);let err=a*b-z;if(err%16)modBad++;if(err){fullBad++;let v=0,t=err;while(t%2===0){v++;t/=2}minVal=Math.min(minVal,v)}maxErr=Math.max(maxErr,Math.abs(err))}assert(!modBad,"integer low bits");
  return {scope:"finite algebraic toy checks only; no KMB, no paid measurement, no official verifier",geometry:{unit_equilateral_three_site_shared_bit:1.5,two_unit_edges_capacity:2,ratio:0.75,units:"bit-distance; not paid"},boolean_joint:{input_mask_pairs:64,mismatches,quotient_rank:quotientRank,baseline_forward_AND:3,candidate_forward_AND:2,minimum_forward_AND_in_XOR_AND_model:quotientRank,cleanup_and_phase_gates_not_counted:true},gf16_projection:{modulus:"x^4+x+1",order:15,outputs:K,basis_scalar_tests:240,mismatches:fourierBad,direct:direct(Array(15).fill(0)).count,pruned:pruned(Array(15).fill(0)).count,counts_exclude_reversible_cleanup:true},integer_low4:{inputs:256,full_schoolbook_partial_products:16,low4_partial_products:10,modular_mismatches:modBad,full_integer_mismatches:fullBad,max_integer_error:maxErr,min_v2_nonzero_error:minVal,counts_exclude_addition_and_cleanup:true}};
}
console.log(JSON.stringify(benchmark(), null, 2));
