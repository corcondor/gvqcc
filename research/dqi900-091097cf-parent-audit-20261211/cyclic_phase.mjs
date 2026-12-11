// For a materialized interpolant in GF(4096)[X]/(X^4095-1), form X^-1 M by index rotation.
// This does not compute the locator or interpolant and is not a KMB splice.
const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>>=1;x<<=1;if(x&4096)x^=0x1053;}return z};
const pow=(x,n)=>{let y=1;for(;n;n>>>=1,x=mul(x,x))if(n&1)y=mul(y,x);return y};
let seed=0x1516327d;const r=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
const calc=(a,x)=>a.reduceRight((t,c)=>mul(t,x)^c,0);
function locator(s) {let p=[1];for(let x of s){let n=Array(p.length+1).fill(0);for(let j=0;j<p.length;j++){n[j]^=mul(x,p[j]);n[j+1]^=p[j];}p=n;}return p;}
function mod(a,p){a=a.slice();for(let i=a.length-1;i>=p.length-1;i--){const c=a[i];if(c)for(let j=0;j<p.length;j++)a[i-p.length+1+j]^=mul(c,p[j]);}return a.slice(0,p.length-1);}
function tr(x){let a=x;for(let i=1;i<12;i++){x=mul(x,x);a^=x;}if(a>1)throw Error();return a;}
const shift=(a,side)=>side===1?[...a.slice(1),a[0]]:[a.at(-1),...a.slice(0,-1)];
let ok=0,wrong=0;
for(let w=1;w<=35;w++){
 let xs=new Set();while(xs.size<w)xs.add(1+r()%4095);xs=[...xs];
 const e=xs.map(()=>1+r()%4095),M=Array(4095).fill(0);
 for(let i=0;i<100;i++)M[r()%4095]=r()&4095;
 M[0]=1+r()%4095; M[4094]=1+r()%4095;
 const P=locator(xs),Q=mod(shift(M,1),P),Q_bad=mod(shift(M,-1),P);
 const H=mod(M,P);const scale=mul(H[0],pow(P[0],4094));
 const usual=P.slice(1).map((a,j)=>mul(a,scale)^(H[j+1]||0));
 if(Q.some((v,i)=>v!==usual[i]))throw Error('quotient');
 let base=0,got=0,mutant=0;
 for(let j=0;j<w;j++){
   const x=xs[j],e0=e[j];
   base^=mul(e0,calc(M,x));
   got^=mul(mul(e0,x),calc(Q,x));
   mutant^=mul(mul(e0,x),calc(Q_bad,x));
 }
 if(base!==got)throw Error('contraction');
 wrong+=tr(base^mutant);ok++;
}
console.log({ok,wrong,domain:'weight 1..35, fixed modulus; tested exact field equality before trace'});
