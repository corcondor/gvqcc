// CPU reference only. Run: node block_projective_reference.js
function blockAudit(){
 const n=35,F=4096;let ex=[],lg=Array(F).fill(-1),v=1;for(let i=0;i<4095;i++){if(lg[v]>=0)throw Error("bad field");lg[v]=i;ex[i]=ex[i+4095]=v;v<<=1;if(v&4096)v^=0x1053}
 const m=(a,b)=>a&&b?ex[lg[a]+lg[b]]:0,I=a=>{if(!a)throw Error("zero inverse");return ex[4095-lg[a]]};
 const ck=(v,s)=>{if(!v)throw Error(s)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const trim=p=>{while(p.length&&!p.at(-1))p.pop();return p};
 const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,j)=>(a[j]||0)^(b[j]||0)));
 const mul=(a,b)=>{if(!a.length||!b.length)return [];let p=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]^=m(a[i],b[j]);return trim(p)};
 const scale=(a,b)=>trim(a.map(x=>m(x,b)));
 const div=(a,b)=>{a=a.slice();let q=Array(Math.max(0,a.length-b.length+1)).fill(0),iv=I(b.at(-1));while(a.length>=b.length){let j=a.length-b.length,k=m(a.at(-1),iv);q[j]=k;for(let i=0;i<b.length;i++)a[i+j]^=m(k,b[i]);trim(a)}return [trim(q),a]};
 const ev=(p,x)=>{let z=0;for(let i=p.length-1;i>=0;i--)z=m(z,x)^p[i];return z};
 const deg=p=>p.length-1,md=B=>Math.max(...B.flat().map(deg)),words=B=>B.flat().reduce((s,p)=>s+p.length,0);
 const mat=(A,B)=>[0,1].map(i=>[0,1].map(j=>add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j]))));
 const xs=Array.from({length:n},(_,i)=>ex[117*i]),nodes=xs.concat(xs.map(x=>m(x,2))),M=Array(71).fill(0);M[70]=1;M[35]=1^ex[35];M[0]=ex[35];
 let state=2026121118>>>0;const rng=k=>{state^=state<<13;state^=state>>>17;state^=state<<5;return(state>>>0)%k};
 function rec(x,t,s,ctr){
   if(x.length===1){
     let a=t[0]===null?0:1,b=t[0]===null?1:t[0];
     let k=(a&&(s[0]<=s[1]||!b))?0:1;ck(k?a||b:a,"pivot");
     let lam=k?(a?I(b):0):b;
     // shifted weak Popov basis: pivot row multiplied by X+x, other row receives lambda times pivot.
     let B=k?[[[1],lam?[lam]:[]],[[],[x[0],1]]]:[[[x[0],1],[]],[lam?[lam]:[],[1]]];
     let out=s.slice();out[k]++;ctr.leaves++;if(k&&a)ctr.leafInv++;return[B,out];
   }
   let l=Math.floor(x.length/2),[A,s1]=rec(x.slice(0,l),t.slice(0,l),s,ctr);
   let rt=x.slice(l).map((p,j)=>{
     let a=ev(A[0][0],p),b=ev(A[0][1],p),c=ev(A[1][0],p),d=ev(A[1][1],p),r=t[l+j];
     let u=r===null?b:a^m(b,r),v=r===null?d:c^m(d,r);
     ck(u||v,"singular block at unprocessed node");ctr.updates++;if(r===null)ctr.infiniteInput++;if(!u)ctr.infiniteOutput++;
     return u?m(v,I(u)):null;
   });
   let[B,s2]=rec(x.slice(l),rt,s1,ctr);
   let C=mat(B,A);ctr.rank7Products+=7*(md(B)+md(A)+1);
   ctr.maxExplicitWords=Math.max(ctr.maxExplicitWords,words(A)+words(B)+words(C));
   return[C,s2];
 }
 let receipt={cases:0,errors:0,forced_valuation:0,coset_collision:0,updates_min:Infinity,updates_max:0,rank7_model_min:Infinity,rank7_model_max:0,rank7_model_sum:0,leaf_inv_min:Infinity,leaf_inv_max:0,projective_infinity_input:0,projective_infinity_output:0,max_explicit_merge_words:0};
 for(let w=0;w<=35;w++)for(let mode=0;mode<8;mode++){
   let support=[];while(support.length<w){let z=(mode===2||mode===3||mode===6||mode===7)?nodes[rng(70)]:1+rng(4095);if(!support.includes(z))support.push(z)}
   let P=[1];for(let x of support)P=mul(P,[x,1]);
   let e=support.map(x=>{if(mode<4)return 1+rng(4095);let d=x;for(let y of support)if(x!==y)d=m(d,x^y);return I(d)});
   let s=Array(70).fill(0),N=[];for(let i=0;i<w;i++){let a=m(e[i],support[i]);N=add(N,scale(div(P,[support[i],1])[0],a));for(let k=0;k<70;k++){s[k]^=a;a=m(a,support[i])}}
   if(w&&mode>=4){ck(s.slice(0,w-1).every(x=>x===0)&&s[w-1]===1,"valuation");receipt.forced_valuation++}
   if(support.some(x=>nodes.includes(x)))receipt.coset_collision++;
   let T=Array(70).fill(0);for(let k=1;k<=70;k++){T[70-k]^=s[k-1];if(k<=35)T[35-k]^=m(M[35],s[k-1])}trim(T);
   let t=nodes.map(x=>ev(T,x)),ctr={updates:0,rank7Products:0,leafInv:0,leaves:0,infiniteInput:0,infiniteOutput:0,maxExplicitWords:0};
   let [B,sd]=rec(nodes,t,[1,0],ctr);
   ck(eq(add(mul(B[0][0],B[1][1]),mul(B[0][1],B[1][0])),M),"determinant");
   for(let i=0;i<2;i++){ck(sd[i]===Math.max(deg(B[i][0])+1,deg(B[i][1])),"shifted degree");ck(nodes.every((x,j)=>(ev(B[i][0],x)^m(t[j],ev(B[i][1],x)))===0),"interpolation")}
   let k=sd[0]<sd[1]?0:1;ck(sd[k]===w&&sd[1-k]===71-w,"minimal degree");
   let [R,Q]=B[k],c=I(Q.at(-1));R=scale(R,c);Q=scale(Q,c);
   let [N2,rem]=div(add(mul(Q,T),R),M);
   ck(eq(P,Q)&&eq(N,N2)&&!rem.length,"P/N");
   receipt.cases++;receipt.updates_min=Math.min(receipt.updates_min,ctr.updates);receipt.updates_max=Math.max(receipt.updates_max,ctr.updates);receipt.rank7_model_min=Math.min(receipt.rank7_model_min,ctr.rank7Products);receipt.rank7_model_max=Math.max(receipt.rank7_model_max,ctr.rank7Products);receipt.rank7_model_sum+=ctr.rank7Products;receipt.leaf_inv_min=Math.min(receipt.leaf_inv_min,ctr.leafInv);receipt.leaf_inv_max=Math.max(receipt.leaf_inv_max,ctr.leafInv);receipt.projective_infinity_input+=ctr.infiniteInput;receipt.projective_infinity_output+=ctr.infiniteOutput;receipt.max_explicit_merge_words=Math.max(receipt.max_explicit_merge_words,ctr.maxExplicitWords);
 }
 receipt.rank7_model_mean=receipt.rank7_model_sum/receipt.cases;receipt.scope="Exact classical projective interpolation reference. Rank7 model for explicit 2x2 polynomial matrix merges uses actual data-dependent degrees; not a gate count, no liveness schedule or KMB. Infinity encoded by host null, pivot and degree on host; coherent port unresolved.";
 return receipt;
}
console.log(JSON.stringify(blockAudit(),null,2));
