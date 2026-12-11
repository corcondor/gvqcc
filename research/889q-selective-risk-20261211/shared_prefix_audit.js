// Independent 69-prefix shared-minor test. CPU only. node shared_prefix_audit.js
function sharedPrefixAudit(){
 const ex=new Uint16Array(8190),lg=new Uint16Array(4096);let x=1;for(let i=0;i<4095;i++){ex[i]=ex[i+4095]=x;lg[x]=i;x<<=1;if(x&4096)x^=0x1053;}if(x!==1)throw Error("field");
 const m=(a,b)=>a&&b?ex[lg[a]+lg[b]]:0,inv=a=>{if(!a)throw Error("zero inverse");return ex[4095-lg[a]];};
 let rng=0x26121269;const rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0;};const nz=()=>1+rand()%4095;
 function axpy(a,b,c,k=0){while(a.length<b.length+k)a.push(0);for(let j=0;j<b.length;j++)a[j+k]^=m(c,b[j]);while(a.length>1&&!a.at(-1))a.pop();return a;}
 function input(w,mode){const set=new Set();while(set.size<w)set.add(ex[rand()%4095]);const roots=[...set],a=roots.map(nz),del=roots.map((x,i)=>roots.reduce((d,y,j)=>i===j?d:m(d,x^y),1));if(mode==="zero34"){for(let i=0;i<w;i++)a[i]=inv(m(roots[i],del[i]));}else if(mode==="h0"||mode==="h1"||mode==="both"){let u;do{u=roots.map(nz);let s=0,t=0,k=mode==="both"?w-2:w-1;for(let i=0;i<k;i++){s^=u[i];t^=m(u[i],inv(roots[i]));}if(mode==="h0")u[w-1]=s;else if(mode==="h1")u[w-1]=m(t,roots[w-1]);else{const l=inv(roots[w-2]),r=inv(roots[w-1]);u[w-2]=m(t^m(r,s),inv(l^r));u[w-1]=s^u[w-2];}}while(u.some(v=>!v));for(let i=0;i<w;i++)a[i]=inv(m(m(u[i],roots[i]),m(del[i],del[i])));}
 const S=new Uint16Array(70);for(let i=0;i<w;i++){let v=a[i];for(let j=0;j<70;j++){v=m(v,roots[i]);S[j]^=v;}}let C=[1];for(const root of roots)C=axpy(C.slice(),C,root,1);let h0=0,h1=0;for(let i=0;i<w;i++){const u=inv(m(m(a[i],roots[i]),m(del[i],del[i])));h0^=u;h1^=m(u,inv(roots[i]));}return {S,C,h0,h1};}
 function prefix(S){let C=[1],B=[1],L=0,k=1,p=1;for(let n=0;n<69;n++){let d=0;for(let j=0;j<C.length&&j<=n;j++)d^=m(C[j],S[n-j]);if(!d){k++;continue;}let old=C.slice();C=axpy(C.map(v=>m(p,v)),B,d,k);if(2*L<=n){L=n+1-L;p=d;B=old;k=1;}else k++;}return {C,B,L,k,p};}
 const disc=(C,S,n)=>C.reduce((a,c,j)=>a^m(c,S[n-j]||0),0);
 function finish(t,S){let {C,B,L,k,p}=t;const A=Array(k).fill(0).concat(B);let d=0,products=0;const mm=(a,b)=>{if(a&&b)products++;return m(a,b);};for(let i=0;i<C.length;i++)d^=mm(C[i],S[69-i]);let P=C.slice();
 if(d){P=C.map(v=>mm(p,v));while(P.length<A.length)P.push(0);for(let i=0;i<A.length;i++)P[i]^=mm(d,A[i]);}
 while(P.length>1&&!P.at(-1))P.pop();return {P,A,d,products};}
 const modes=[["all",36*64],["w35",2048],["h0",512],["h1",512],["both",512],["zero34",128]];
 const results={seed:"0x26121269",cases:0,locator_errors:0,modes:{},boundary_cost_definition:"nonzero field products in last discrepancy and projective update; excludes prefix, normalization, phase and uncomputation"};
 for(const [mode,N] of modes){let prod=0,max=0,updates=0,h0=0,h1=0,both=0;for(let i=0;i<N;i++){const w=mode==="all"?i%36:35,z=input(w,mode),t=prefix(z.S),f=finish(t,z.S);if(t.L!==w)throw Error("prefix degree "+mode);const u=inv(f.P[0]);if(f.P.map(v=>m(v,u)).join()!==z.C.join())throw Error("locator "+mode);
 if(w===35){if(t.C.length>36||f.A.length>36)throw Error("degree bounds");for(let n=35;n<69;n++){if(disc(t.C,z.S,n)||disc(f.A,z.S,n))throw Error("shared kernel");}if(disc(f.A,z.S,69)!==t.p)throw Error("pivot residual");const s0=t.k!==1,s1=f.A.length!==36;if(s0!==(z.h0===0)||s1!==(z.h1===0))throw Error("minor classifier");h0+=s0;h1+=s1;both+=s0&&s1;}else if(f.d)throw Error("low degree nonzero residual");prod+=f.products;max=Math.max(max,f.products);updates+=!!f.d;}
 results.modes[mode]={cases:N,errors:0,H0_singular:h0,H1_singular:h1,both_singular:both,nonzero_final_updates:updates,mean_boundary_field_products:prod/N,max_boundary_field_products:max};results.cases+=N;}
 return results;
}
console.log(JSON.stringify(sharedPrefixAudit(),null,2));
