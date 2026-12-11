// Research only; CPU reference, not a coherent decoder. Run: node loewner_reference.js
function audit(){
 const n=35,d=70,F=4096,mod=0x1053;
 const ex=Array(8190),log=Array(F).fill(-1);let z=1;
 for(let i=0;i<4095;i++){if(log[z]>=0)throw Error("field");ex[i]=ex[i+4095]=z;log[z]=i;z<<=1;if(z&4096)z^=mod;}
 const mul=(a,b)=>a&&b?ex[log[a]+log[b]]:0,inv=a=>{if(!a)throw Error("zero");return ex[4095-log[a]]},pow=(a,k)=>a?ex[((log[a]*k)%4095+4095)%4095]:+(k===0);
 const check=(x,msg)=>{if(!x)throw Error(msg)},xor=a=>a.reduce((u,v)=>u^v,0);
 const a=1,b=ex[n],xs=Array.from({length:n},(_,i)=>ex[117*i]),ys=xs.map(x=>mul(2,x)),nodes=xs.concat(ys);
 check(new Set(nodes).size===70&&xs.every(x=>pow(x,n)===a)&&ys.every(y=>pow(y,n)===b),"cosets");
 const xp=xs.map(x=>Array.from({length:n},(_,j)=>pow(x,j-n+1))),yp=ys.map(y=>Array.from({length:n},(_,j)=>pow(y,j-n+1)));
 // V inverse uses x^{-j}; direct Horner evaluation of U,W uses x^{34-j}.
 const vx=xs.map(x=>Array.from({length:n},(_,j)=>pow(x,-j))),vy=ys.map(y=>Array.from({length:n},(_,j)=>pow(y,-j)));
 const evaluate=(p,x)=>{let r=0;for(let j=p.length-1;j>=0;j--)r=mul(r,x)^p[j];return r};
 const eval35=(s,x,off)=>{let r=0;for(let j=0;j<n;j++)r=mul(r,x)^s[off+j];return r};
 const chart=s=>nodes.map((x,i)=>mul(i<n?b:a,eval35(s,x,0))^eval35(s,x,n));
 const loewner=t=>xs.map((x,i)=>ys.map((y,j)=>mul(t[i]^t[n+j],inv(x^y))));
 const matmul=(A,B)=>A.map(row=>Array.from({length:B[0].length},(_,j)=>xor(row.map((v,k)=>mul(v,B[k][j])))));
 const tr=A=>A[0].map((_,j)=>A.map(row=>row[j]));
 const equal=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
 const trim=p=>{while(p.length&&!p[p.length-1])p.pop();return p};
 const add=(p,q)=>trim(Array.from({length:Math.max(p.length,q.length)},(_,i)=>(p[i]||0)^(q[i]||0)));
 const pmul=(p,q)=>{if(!p.length||!q.length)return [];let r=Array(p.length+q.length-1).fill(0);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)r[i+j]^=mul(p[i],q[j]);return trim(r)};
 const scale=(p,x)=>trim(p.map(v=>mul(v,x)));
 const div=(p,q)=>{check(q.length,"divide");p=p.slice();const out=Array(Math.max(0,p.length-q.length+1)).fill(0);const u=inv(q.at(-1));while(p.length>=q.length){const j=p.length-q.length,k=mul(p.at(-1),u);out[j]=k;for(let i=0;i<q.length;i++)p[j+i]^=mul(k,q[i]);trim(p)}return [trim(out),p]};
 const rank=A=>{A=A.map(r=>r.slice());let k=0;for(let j=0;j<A[0].length&&k<A.length;j++){let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[k],A[i]]=[A[i],A[k]];let u=inv(A[k][j]);for(let i=k+1;i<A.length;i++){let c=mul(A[i][j],u);for(let h=j;h<A[i].length;h++)A[i][h]^=mul(c,A[k][h]);}k++;}return k};
 const M=Array(71).fill(0);M[70]=1;M[35]=a^b;M[0]=mul(a,b);
 let basisEntries=0;
 for(let k=0;k<70;k++){let s=Array(70).fill(0);s[k]=1;let t=chart(s),L=loewner(t),H=Array.from({length:n},(_,i)=>s.slice(i,i+n));let C=matmul(matmul(vx,H),tr(vy));for(let i=0;i<n;i++)for(let j=0;j<n;j++){check(C[i][j]===mul(L[i][j],mul(mul(xs[i],ys[j]),inv(mul(a,b)))),"Loewner identity basis "+k);basisEntries++;}}
 check(rank(tr(Array.from({length:70},(_,k)=>chart(Array.from({length:70},(_,i)=>+(i===k))))))===70,"chart rank");
 let rng=2026121117>>>0;function rand(k){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;rng>>>=0;return rng%k}
 let cases=0,forced=0,nodeCollisionCases=0,rankChecks=0,reconstructionChecks=0,regular=0,weights=[];
 for(let w=0;w<=35;w++)for(let m=0;m<8;m++){
   let supp=[];while(supp.length<w){let x=(m===2||m===3||m===6||m===7)?nodes[rand(nodes.length)]:1+rand(4095);if(!supp.includes(x))supp.push(x)}
   let P=[1];for(let x of supp)P=pmul(P,[x,1]);
   let e=supp.map(x=>{if(m<4)return 1+rand(4095);let D=1;for(let y of supp)if(x!==y)D=mul(D,x^y);return inv(mul(x,D))});
   let s=Array(70).fill(0);for(let i=0;i<w;i++){let v=e[i];for(let k=0;k<70;k++){v=mul(v,supp[i]);s[k]^=v}}
   if(m>=4&&w){check(s.slice(0,w-1).every(x=>!x)&&s[w-1]===1,"forced valuation");forced++}
   if(supp.some(x=>nodes.includes(x)))nodeCollisionCases++;
   let T=Array(70).fill(0);for(let k=1;k<=70;k++){T[70-k]^=s[k-1];if(k<=35)T[35-k]^=mul(a^b,s[k-1]);}trim(T);
   let t=chart(s);check(nodes.every((x,i)=>evaluate(T,x)===t[i]),"T chart");
   let L=loewner(t);check(rank(L)===w,"rank");rankChecks++;
   let r0=M.slice(),r1=T.slice(),p0=[],p1=[1],steps=0;
   while(r1.length>35){let [q,r]=div(r0,r1);[r0,r1]=[r1,r];[p0,p1]=[p1,add(p0,pmul(q,p1))];steps++}
   let c=inv(p1.at(-1));let P2=scale(p1,c),R2=scale(r1,c);let [N2,rem]=div(add(pmul(P2,T),R2),M);
   check(!rem.length&&equal(P,P2),"denominator weight "+w+" mode "+m);
   let N=[];for(let i=0;i<w;i++){let [q,r]=div(P,[supp[i],1]);check(!r.length,"factor");N=add(N,scale(q,mul(e[i],supp[i])))}
   check(equal(N,N2),"numerator");reconstructionChecks++;cases++;if(m<4)regular++;
 }
 return {field_poly:"0x1053",coset_alpha:a,coset_beta:b,primitive_element:2,basis_entries_checked:basisEntries,chart_rank:70,cases,regular_cases:regular,forced_valuation_cases:forced,coset_collision_cases:nodeCollisionCases,rank_checks:rankChecks,reconstruction_checks:reconstructionChecks,errors:0,scope:"classical exact arithmetic; EEA reference with data-dependent loops, no physical synthesis, no paid claim"};
}
console.log(JSON.stringify(audit(),null,2));
