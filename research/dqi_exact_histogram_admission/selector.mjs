// Research-only exact normalized gauge selector; no physical KMB splice.
// Input must be extracted and normalized in common trace-dual coordinates (#357/#360).
function field(bits=12,mod=0x1053){
 const q=1<<bits;
 function mul(a,b){let v=0;while(b){if(b&1)v^=a;b>>>=1;a<<=1;if(a&q)a^=mod;}return v;}
 const inv=new Uint16Array(q);
 for(let a=1;a<q;a++){let b=a,n=q-2,v=1;while(n){if(n&1)v=mul(v,b);b=mul(b,b);n>>>=1;}if(mul(a,v)!==1)throw Error("not a field");inv[a]=v;}
 return {q,mul,div:(a,b)=>{if(!b)throw Error("division by zero");return mul(a,inv[b]);}};
}
function select({rows,mu,muResidual=null,K,anchors=[],allowUnrestricted=false,exception=null,field:F}){
 const {q,mul,div}=F;
 if(!Number.isInteger(mu)||mu<=0||mu>=q||!Number.isInteger(K)||K<0||K>=q)throw Error("bad normalized input");
 const byC=new Map();
 for(const [c,r] of rows){if(!Number.isInteger(c)||!Number.isInteger(r)||c<0||c>=q||r<0||r>=q||byC.has(c))throw Error("bad/distinct normalized rows");byC.set(c,r);}
 if(muResidual!==null&&(!Number.isInteger(muResidual)||muResidual<0||muResidual>=q))throw Error("bad mu-only residual");
 const bonus=dm=>Number(muResidual!==null&&muResidual===dm);
 const direct=(dl,dm)=>rows.reduce((n,[c,r])=>n+Number((r^dl^mul(c,dm))===0),bonus(dm));
 const old=direct(0,0), candidates=new Map();
 function add(dl,dm,regular){if(dm===mu)return;const key=dl*q+dm;const prior=candidates.get(key);if(prior&&prior.regular!==regular)throw Error("histogram inconsistency");candidates.set(key,{dl,dm,regular});}
 add(0,0,old);
 // Fixed invariant dl = K dm: count every slope in one histogram.
 const H=new Uint16Array(q);let fixed=0;
 for(const [c,r] of rows){if(c===K){fixed+=Number(r===0);}else H[div(r,c^K)]++;}
 for(let dm=0;dm<q;dm++)add(mul(K,dm),dm,fixed+H[dm]+bonus(dm));
 // A line through anchor a contains exactly 1 + histogram[dm] finite rows.
 if(allowUnrestricted)for(const a of new Set(anchors)){
  if(!byC.has(a))throw Error("anchor absent from normalized finite rows");
  const ra=byC.get(a),hist=new Uint16Array(q);
  for(const [c,r] of rows){if(c!==a)hist[div(r^ra,c^a)]++;}
  for(let dm=0;dm<q;dm++)add(ra^mul(a,dm),dm,1+hist[dm]+bonus(dm));
 }
 let max=old;for(const c of candidates.values())max=Math.max(max,c.regular);
 const oldExtra=exception===null?0:Number(Boolean(exception(0,0)));
 let best={dl:0,dm:0,regular:old,score:old+oldExtra};let exceptionCalls=exception===null?0:1;
 for(const c of candidates.values()){
  if(exception===null){if(c.regular>=old+2&&c.regular>best.regular)best={...c,score:c.regular};continue;}
  if(c.regular+1<max||c.regular+1<=best.score)continue;
  const e=Number(Boolean(exception(c.dl,c.dm)));exceptionCalls++;
  const score=c.regular+e;if(score>best.score)best={...c,score};
 }
 if(best.regular!==direct(best.dl,best.dm))throw Error("selected count disagreement");
 return { ...best,oldRegular:old,oldScore:old+oldExtra,regularMaximum:max,candidateCount:candidates.size,exceptionCalls,minimumPaidSaving:11*(exception===null?Math.max(0,best.regular-old-1):best.score-old-oldExtra),unrestricted:best.dl!==mul(K,best.dm)};
}
function selftest(){
 let seed=19;const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
 let cases=0;
 for(let k=0;k<120;k++){
  const F=field(4,0x13),rows=Array.from({length:16},(_,i)=>[i,rng(16)]).filter(()=>rng(4)!==0);
  const mu=1+rng(15),K=rng(16),muResidual=k%2?rng(16):null,anchors=rows.filter(()=>rng(2)).map(r=>r[0]);
  const ex=(dl,dm)=>(dl^dm^k)%3===0;
  const args={rows,mu,muResidual,K,anchors,allowUnrestricted:!!(k%2),field:F};
  const count=(dl,dm)=>rows.reduce((n,[c,r])=>n+Number(!(r^dl^F.mul(c,dm))),Number(muResidual!==null&&dm===muResidual));
  let max=-1;for(let dl=0;dl<16;dl++)for(let dm=0;dm<16;dm++){
   if(dm===mu)continue;
   if(dl!==F.mul(K,dm)&&!(args.allowUnrestricted&&anchors.some(a=>!(rows.find(r=>r[0]===a)[1]^dl^F.mul(a,dm)))))continue;
   max=Math.max(max,count(dl,dm)+Number(ex(dl,dm)));
  }
  const exact=select({...args,exception:ex}),safe=select(args);
  if(exact.score!==max||safe.regular!==count(safe.dl,safe.dm)||safe.minimumPaidSaving>11*(count(safe.dl,safe.dm)+Number(ex(safe.dl,safe.dm))-count(0,0)-Number(ex(0,0))))throw Error("brute force mismatch");
  cases++;
 }
 const F=field(),K=2131,dm=123,dl=F.mul(K,dm);
 const rows=Array.from({length:4024},(_,c)=>[c,c<30?(dl^F.mul(c,dm)):rng(4096)]);
 const r=select({rows,mu:456,muResidual:dm,K,field:F});
 if(r.regular<31||r.unrestricted||r.minimumPaidSaving<=0)throw Error("planted fixed-orbit failure");
 return {smallFieldExhaustiveComparisons:cases,syntheticGF4096:{rows:4025,selected:r}};
}
export {field,select,selftest};
console.log(JSON.stringify(selftest(),null,2));
