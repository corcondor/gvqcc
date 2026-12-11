// Standalone GF(4096) CPU reference. NOT a reversible circuit, NOT adopted.
// node shared_hankel_audit.js
function audit(){
 const ex=new Uint16Array(8190),lg=new Uint16Array(4096);let x=1;
 for(let i=0;i<4095;i++){ex[i]=ex[i+4095]=x;lg[x]=i;x<<=1;if(x&4096)x^=0x1053;if(x===1&&i!==4094)throw Error("period");}if(x!==1)throw Error("field");
 const mul=(a,b)=>a&&b?ex[lg[a]+lg[b]]:0, inv=a=>{if(!a)throw Error("inverse zero");return ex[4095-lg[a]];};
 let seed=0x26121235;function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;} const nonzero=()=>1+rand()%4095;
 function support(w){const a=new Set();while(a.size<w)a.add(ex[rand()%4095]);return [...a];}
 function input(w,mode){const roots=support(w),a=roots.map(()=>nonzero());if(mode!=="natural"&&mode!=="balanced"){const del=roots.map((x,i)=>roots.reduce((d,y,j)=>i===j?d:mul(d,x^y),1));
 if(mode==="first34zero"){for(let i=0;i<w;i++)a[i]=inv(mul(roots[i],del[i]));}
 else {let u;do{u=roots.map(()=>nonzero());let s=0,t=0;const k=mode==="both"?w-2:w-1;for(let i=0;i<k;i++){s^=u[i];t^=mul(u[i],inv(roots[i]));}
 if(mode==="H0")u[w-1]=s;else if(mode==="H1")u[w-1]=mul(t,roots[w-1]);else{const l=inv(roots[w-2]),r=inv(roots[w-1]);u[w-2]=mul(t^mul(r,s),inv(l^r));u[w-1]=s^u[w-2];}}while(u.some(z=>!z));
 for(let i=0;i<w;i++)a[i]=inv(mul(mul(a[i]=u[i],roots[i]),mul(del[i],del[i])));
 }}
 const s=new Uint16Array(70);for(let i=0;i<w;i++){let v=a[i];for(let j=0;j<70;j++){v=mul(v,roots[i]);s[j]^=v;}}
 let p=[1];for(const z of roots){const q=new Array(p.length+1).fill(0);for(let j=0;j<p.length;j++){q[j]^=mul(z,p[j]);q[j+1]^=p[j];}p=q;}
 return {roots,a,s,p};}
 function shared(s){const rows=Array.from({length:34},(_,i)=>Uint16Array.from(s.slice(i,i+36)));let r=0,products=0,inverses=0;const piv=[];
 const m=(a,b)=>{if(a&&b)products++;return mul(a,b);};
 for(let j=0;j<35&&r<34;j++){let k=r;while(k<34&&!rows[k][j])k++;if(k===34)continue;[rows[k],rows[r]]=[rows[r],rows[k]];const u=inv(rows[r][j]);inverses++;for(let h=j;h<36;h++)rows[r][h]=m(rows[r][h],u);for(let i=0;i<34;i++){if(i===r)continue;let v=rows[i][j];if(!v)continue;for(let h=j;h<36;h++)rows[i][h]^=m(v,rows[r][h]);}piv.push(j);r++;}
 const t=Array.from({length:35},(_,i)=>i).find(i=>!piv.includes(i)),A=new Uint16Array(36),B=new Uint16Array(36);A[t]=1;B[35]=1;
 for(let i=0;i<r;i++){A[piv[i]]=rows[i][t];B[piv[i]]=rows[i][35];}
 const res=P=>P.reduce((d,v,j)=>d^m(v,s[34+j]),0);const ra=res(A),rb=res(B);let P;
 if(ra){if(r!==34)throw Error("rank");P=Array.from(B,(v,j)=>m(ra,v)^m(rb,A[j]));}else{if(rb)throw Error("inconsistent");P=Array.from(A);}
 while(P.length>1&&!P.at(-1))P.pop();const z=inv(P.at(-1));inverses++;P=P.map(v=>m(v,z));
 return {P,r,ra,H0:!!A[34],H1:!!A[0],products,inverses};}
 function bm(s){let c=[1],b=[1],L=0,k=1,p=1,products=0;const m=(a,b)=>{if(a&&b)products++;return mul(a,b);};
 for(let n=0;n<70;n++){let d=0;for(let j=0;j<c.length&&j<=n;j++)d^=m(c[j],s[n-j]);if(!d){k++;continue;}const old=c.slice();c=c.map(v=>m(v,p));while(c.length<b.length+k)c.push(0);for(let j=0;j<b.length;j++)c[j+k]^=m(d,b[j]);while(c.length>1&&!c.at(-1))c.pop();if(2*L<=n){L=n+1-L;b=old;p=d;k=1;}else k++;}
 const u=inv(c[0]);return {P:c.map(v=>m(v,u)).reverse(),products};}
 function parity(v){let p=0;while(v){p^=1;v&=v-1;}return p;}
 function phase(P,{roots,a,s}){const C=P.slice().reverse(),w=P.length-1,omega=Array(w).fill(0),der=Array(w).fill(0);for(let i=0;i<w;i++){for(let j=0;j<=i;j++)omega[i]^=mul(C[j],s[i-j]);if((i+1)&1)der[i]=C[i+1];}const ev=(p,x)=>p.reduceRight((t,v)=>mul(t,x)^v,0);let got=0,truth=0,n=0;const truthMap=new Map(roots.map((x,i)=>[x,a[i]]));for(let i=0;i<4095;i++){let x=ex[i],z=inv(x),mask=rand()&4095;truth^=parity(mask&(truthMap.get(x)||0));if(!ev(C,z)){let v=mul(ev(omega,z),inv(ev(der,z)));if(v!==truthMap.get(x))throw Error("amplitude");got^=parity(mask&v);n++;}}if(got!==truth||n!==w)throw Error("phase");}
 const result={seed:"0x26121235",field:"GF(4096), 0x1053",modes:{},failures:0,phase_cases:0,rank35_products:0,rank35_bm_products:0,rank35_cases:0};
 const plans=[["balanced",36*64],["natural",2048],["H0",512],["H1",512],["both",512],["first34zero",128]];
 for(const [mode,N] of plans){let both=0,first=0,second=0,pc=0,psum=0,bsum=0;for(let i=0;i<N;i++){const w=mode==="balanced"?i%36:mode==="natural"?34+i%2:35;const z=input(w,mode),v=shared(z.s),b=bm(z.s);if(v.P.join()!==z.p.join()||b.P.join()!==z.p.join()||v.r!==Math.min(34,w)||!!v.ra!==(w===35))throw Error(mode+" locator/rank");if(w===35){if(!v.H0)first++;if(!v.H1)second++;if(!v.H0&&!v.H1)both++;if(mode==="H0"&&v.H0||mode==="H1"&&v.H1||mode==="both"&&(v.H0||v.H1))throw Error("forced singular");if(mode==="first34zero"&&z.s.slice(0,34).some(Boolean))throw Error("zeros");result.rank35_products+=v.products;result.rank35_bm_products+=b.products;result.rank35_cases++;}
 if(i<24){phase(v.P,z);pc++;}psum+=v.products;bsum+=b.products;}
 result.modes[mode]={cases:N,H0_singular_weight35:first,H1_singular_weight35:second,both_singular_weight35:both,locator_errors:0,phase_cases:pc,phase_errors:0,mean_nonzero_field_products:psum/N,mean_BM_nonzero_field_products:bsum/N};result.phase_cases+=pc;}
 result.total_cases=plans.reduce((s,[_,n])=>s+n,0);result.rank35_mean_products=result.rank35_products/result.rank35_cases;result.rank35_mean_BM_products=result.rank35_bm_products/result.rank35_cases;return result;
}
console.log(JSON.stringify(audit(),null,2));
