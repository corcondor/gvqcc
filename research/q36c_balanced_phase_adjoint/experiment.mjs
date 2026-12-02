// SPDX-License-Identifier: Apache-2.0
// Model uses #596/#598 public weights and counts. No physical KMB claim.
function experiment() {
 const W=[[2308,3015,2308],[74,1010,74],[1421,632,1421],[3536,1997,3536],[1463,1235,1463],[3772,3676,3772],[1971,1010,1971],[2974,1404,2974],[3350,2036,3350],[334,3303,334],[2819,792,2819]];
 let seed=20261202; function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)&4095}
 function gf(a,b){let z=0;while(b){if(b&1)z^=a;b>>>=1;a<<=1;if(a&4096)a^=0x1053}return z}
 function add(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)^(b[i]||0))}
 function mul(a,b){let z=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]^=gf(a[i],b[j]);return z}
 function mm(a,b){return [add(mul(a[0],b[0]),mul(a[1],b[2])),add(mul(a[0],b[1]),mul(a[1],b[3])),add(mul(a[2],b[0]),mul(a[3],b[2])),add(mul(a[2],b[1]),mul(a[3],b[3]))]}
 // Canonical polynomial lengths: trim zeros only for comparison, never for arithmetic costing.
 function trim(a){let b=a.slice();while(b.length>1&&!b[b.length-1])b.pop();return b}
 function mat(A,V){let r=[[1],[0],[0],[1]];for(let j=0;j<A.length;j++)r=mm([A[j],V[j],[1],[0]],r);return r.map(trim)}
 function par(x){x^=x>>>8;x^=x>>>4;x^=x>>>2;x^=x>>>1;return x&1}
 function dot(a,m){let v=0;for(let j=0;j<a.length;j++)v^=par(a[j]&(m[j]||0));return v}
 function direct(a,b,m){let v=0;for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)v^=par(gf(a[j],b[k])&(m[j+k]||0));return v}
 function phase(R,L,M){let v=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)v^=direct(R[2*i+k],L[2*k+j],M[2*i+j]);return v}
 function build(k){let n=0;for(let i=2;i<=k;i++)n+=i+1;for(let i=2;i<k;i++)n+=i+1;return n}
 function sum(a){return a.reduce((x,y)=>x+y,0)}
 function rankcertificate(R,L,M){ // Actual binary cross-bank bilinear form for the selected mask.
   let rl=R.map(a=>a.length),ll=L.map(a=>a.length);
   let ro=rl.map((_,i)=>12*sum(rl.slice(0,i))),lo=ll.map((_,i)=>12*sum(ll.slice(0,i)));
   let rows=Array(12*sum(rl)).fill(0n);
   for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++){
      let r=2*i+k,l=2*k+j,m=M[2*i+j];
      for(let a=0;a<rl[r];a++)for(let b=0;b<ll[l];b++)for(let u=0;u<12;u++)for(let v=0;v<12;v++)
        if(par(gf(1<<u,1<<v)&(m[a+b]||0)))rows[ro[r]+12*a+u]^=1n<<BigInt(lo[l]+12*b+v);
   }
   let basis=new Map(), coords=[];
   for(let x of rows){let c=0n;while(x){let t=x.toString(2).length-1;if(basis.has(t)){let z=basis.get(t);x^=z.row;c^=1n<<BigInt(z.idx)}else{let idx=basis.size;basis.set(t,{row:x,idx});c^=1n<<BigInt(idx);break}}coords.push(c)}
   let bRows=Array.from(basis.values()).map(x=>x.row); 
   for(let i=0;i<rows.length;i++){let z=0n;for(let j=0;j<bRows.length;j++)if((coords[i]>>BigInt(j))&1n)z^=bRows[j];if(z!==rows[i])throw Error("rank decomposition mismatch")}
   function pack(B){let x=0n,i=0n;for(let a of B)for(let v of a){x|=BigInt(v)<<i;i+=12n}return x}
   function parityBig(x){let p=0;while(x){x&=x-1n;p^=1}return p}
   let rVal=pack(R),lVal=pack(L),active=0n;
   for(let i=0;i<rows.length;i++)if((rVal>>BigInt(i))&1n)active^=coords[i];
   let out=0;for(let j=0;j<bRows.length;j++)if((active>>BigInt(j))&1n)out^=parityBig(bRows[j]&lVal);
   if(out!==phase(R,L,M))throw Error("compiled Clifford phase mismatch");
   return {left_bits:12*sum(ll),right_bits:12*sum(rl),conditional_CZ: bRows.length,paid_for_bilinear_phase:0}
 }
 let models=[],certs=[],checks=0;
 for(let n=3;n<=11;n++){
   const weights=W.slice(-n);weights[0]=[1]; // factor the public first weight out of column two, as in #598
   let old=n*(34-n)+n*(n+1)/2, fwd=build(n)+130;
   let cuts=[];
   for(let k=1;k<n;k++){
     // Both split matrices recomputed, all local build histories retained until HMR cleanup.
     let repay=build(k)+build(n-k);
     // For k>=2, two variable column histories contain build(k) words; retain also input-derived coefficients if not in existing input registers.
     let optimistic=old-fwd-repay;
     // Retaining the entire left history avoids its recomputation, but not physical placement.
     let ck=old-fwd-build(n-k);
     cuts.push({k,repay,optimistic_paid_saved:42*optimistic,checkpoint_paid_saved:42*ck,split_history_bits:12*repay,checkpoint_history_bits:12*build(k)})
   }
   let best=cuts.reduce((a,b)=>a.optimistic_paid_saved>=b.optimistic_paid_saved?a:b);
   let retained=cuts.find(x=>x.k===n-2);
   models.push({steps:n,old_field_products:old,forward_field_products:fwd,old_ccx:42*old,split:best,checkpoint_last_two:retained});
   for(let t=0;t<24;t++){
     let A=Array.from({length:n},()=>[rand(),rand()]);if(t%7===0)A[t%n]=[0,0];
     let T=mat(A,weights), M=T.map(a=>Array.from({length:a.length},rand));
     let expected=T.reduce((p,a,i)=>p^dot(a,M[i]),0);
     for(let k=1;k<n;k++){
       let L=mat(A.slice(0,k),weights.slice(0,k)),R=mat(A.slice(k),weights.slice(k));
       if(JSON.stringify(mm(R,L).map(trim))!==JSON.stringify(T))throw Error("matrix factor mismatch");
       if(phase(R,L,M)!==expected)throw Error("adjoint phase mismatch");
       if(t===1&&k===best.k&&[6,8,11].includes(n))certs.push({steps:n,split:k,...rankcertificate(R,L,M)});
       checks++;
     }
   }
 }
 return {checks,mismatches:0,physical_parent:"3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f",models,certs,limitations:"Arithmetic and exact bilinear phase only. No full KMB, no physical allocator, forward intermediate erasure not priced, no native or official score."};
}
console.log(JSON.stringify(experiment(),null,2));
