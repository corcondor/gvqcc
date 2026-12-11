// GF(4096) restricted pair-gap reciprocal. Run: node compile.mjs [--ops]

const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>>=1;x<<=1;if(x&4096)x^=0x1053;}return z};
const pow=(x,n)=>{let y=1;for(;n;n>>>=1,x=mul(x,x))if(n&1)y=mul(y,x);return y};
const groups=new Map();
for(let x=1;x<4096;x++){let k=[0,1,8,9].map(a=>pow(x^a,273)).join(',');if(!groups.has(k))groups.set(k,[]);groups.get(k).push(x);}

const assert=(b,m)=>{if(!b)throw new Error(m)};
const pairs=[...groups.values()].filter(g=>g.length===2);
assert(Math.max(...[...groups.values()].map(g=>g.length))===2&&pairs.length===144,'bucket shape');
const S=[0,...[...new Set(pairs.map(([x,y])=>x^y))].sort((x,y)=>x-y)];
const col=(a,i)=>a.reduce((m,x,j)=>m|(((x>>i)&1)<<j),0);
const inv=S.map(s=>s?pow(s,4094):0);
const rem=(a,m)=>{for(let i=15;i>=0;i--)if((m>>i&1)&&a[i])m^=a[i];return m;};
function add(a,m){m=rem(a,m);if(!m)return 0;a[31-Math.clz32(m)]=m;return 1;}
function solve(a,m) {
 let coeff=0;
 for(let i=15;i>=0;i--) if(m>>i&1){assert(a[i],'outside span');m^=a[i][0];coeff^=a[i][1];}
 return coeff;
}
function tracked(a,m,v){
 for(let i=15;i>=0;i--)if(m>>i&1){if(a[i]){m^=a[i][0];v^=a[i][1];}else{a[i]=[m,v];return 1;}}
 return 0;
}
const lin=[], linTracked=[], basisOutputs=[];
for(let i=0;i<12;i++){const p=col(S,i);add(lin,p);tracked(linTracked,p,1<<i);}
for(let i=0;i<12;i++)add(basisOutputs,rem(lin,col(inv,i)));
const rank=a=>a.filter(Boolean).length;
const forms=[[0,0]];
for(let [f,w] of linTracked.filter(Boolean))forms.push(...forms.map(([v,u])=>[v^f,u^w]));
const selected=[], generation=[];
for(let i=1;i<forms.length;i++)for(let j=1;j<i;j++){
 const [a,A]=forms[i], [b,B]=forms[j], v=rem(lin,a&b);
 if(v&&rem(basisOutputs,v)===0&&add(generation,v))selected.push([a,b,A,B]);
}
assert(selected.length===rank(basisOutputs)&&selected.length===7,'rank');
const full=linTracked.slice();
selected.forEach(([a,b],j)=>tracked(full,a&b,1<<(12+j)));
const C=Array.from({length:12},(_,i)=>solve(full,col(inv,i)));
// Universal reversible extension: S=q0..11, output=q12..23, work=q24..26.
const tape=[], push=(g,...q)=>tape.push([g,...q]);
const each=(m,f)=>{for(let i=0;m;m>>>=1,i++)if(m&1)f(i);};
C.forEach((m,i)=>each(m&4095,j=>push('CX',j,12+i)));
selected.forEach(([,,A,B],j)=>{
 each(A,i=>push('CX',i,24)); each(B,i=>push('CX',i,25));
 push('CCX',24,25,26);
 C.forEach((m,i)=>{if(m>>(12+j)&1)push('CX',26,12+i);});
 push('CCX',24,25,26);
 each(B,i=>push('CX',i,25)); each(A,i=>push('CX',i,24));
});
const program=(s,o,back=false)=>{
 let z=(o<<12)|s;
 for(let t of back?tape.slice().reverse():tape){
   let [g,a,b,c]=t;
   if((z>>a&1)&&(g==='CX'||z>>b&1))z^=1<<(g==='CX'?b:c);
 }
 return z;
};
const parity=x=>{let p=0;while(x){p^=1;x&=x-1;}return p;};
function fastInv(s) {
 let f=s; selected.forEach(([,,A,B],j)=>{f|=(parity(A&s)&parity(B&s))<<(12+j);});
 return C.reduce((v,m,i)=>v|(parity(f&m)<<i),0);
}
for(let s=0;s<4096;s++)for(let o of [0,4095, (s*2129)&4095]){
 let z=program(s,o);
 assert(z===((o^fastInv(s))<<12|s),'tape/work');
 assert(program(z&4095,z>>>12,true)===(o<<12|s),'inverse');
}
for(let j=0;j<S.length;j++)assert(fastInv(S[j])===inv[j],'promised inverse');
// y^2+y normalized solution with y bit zero = 0; linear via 11 basis columns.
const L=[], insert=(m,v)=>{while(m){const i=31-Math.clz32(m);if(!L[i]){L[i]=[m,v];return;}m^=L[i][0];v^=L[i][1];}};
for(let i=1;i<12;i++){let x=1<<i;insert(mul(x,x)^x,x);}
function half(z){let q=0;while(z){let i=31-Math.clz32(z);assert(L[i],'nonsplit');z^=L[i][0];q^=L[i][1];}return q;}
for(let [x,y] of pairs){
 const s=x^y,p=mul(x,y),t=fastInv(s);
 const v=mul(s,half(mul(p,mul(t,t)))),w=v^s;
 assert((v===x&&w===y)||(v===y&&w===x),'pair roots');
 for(let i=0;i<12;i++)for(let j=0;j<12;j++){
   let a=1<<i,b=1<<j,u=mul(a,v)^mul(b,w);
   assert(mul(u^mul(w,a^b),t)===a,'same reciprocal for amplitudes');
 }
}
const H=tape.reduce((o,[g])=>(o[g]=(o[g]??0)+1,o),{});
const report={gaps:S,linearRank:rank(lin),quotientRank:rank(basisOutputs),
              masks:selected.map(p=>p.slice(2)), C, H,qubits:27,
              gates:tape.length,disjointPairs:pairs.length,
              value_restore_roundtrip_cases:4096*3,amplitude_basis_pairs:144*144};
if(typeof process!=='undefined'&&process.argv.includes('--ops')){
 console.log(tape.map(([g,...q])=>g+' '+q.map(i=>'q'+i).join(' ')).join('\n'));
}else console.log(JSON.stringify(report));
