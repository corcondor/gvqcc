# 70症候の再利用：線形な捨て方とコヒーレントな作業域の制約

全70語を出発点とするGF(4096)の復号、非零ラベル4095個、重み35以下。これは**設計制約**であり、実行paidの下限や現行KMBの完成報告ではない。

1. 合法入力集合を C とする。任意の異なる70ラベルを固定すると、誤り係数から70症候への行列 `V[j,i]=α_i^(j+1)` は Vandermonde に非零対角行列を掛けたものなので可逆。任意の症候差 δ に対し V⁻¹δ を35要素ずつ二分すれば、合法な e,e' の二つの症候の XOR が δ になる。よって **C+C=GF(4096)^70**。任意のGF(2)線形射影（定数を足すアフィン版も同じ）で1ビットでも情報を落とせば、その核の非零元で衝突する。単に「固定CX前処理でゼロ線を作れない」より強く、**短い固定線形要約そのものが単射にならない**。実行時に計算する非線形な証拠、入力量子状態を保持するダーティ借用、あるいは狭い入力条件は別の話。
2. D = |C| = Σ_(j=0)^35 binom(4095,j)·4095^j。二つの合法な誤りの差は高々70個の根で支持されるため、同じVandermondeの議論で70症候は単射。正確な整数計算で 2^706 < D < 2^707。合法計算基底間の重ね合わせを含めて、最終チャネルが指定された等長写像である場合、**889Qでは任意の途中の生きた非零測定履歴でも、条件付きのクリーン線は高々182**。必要な仮定は、この889Qの外に途中のコヒーレントな量子記憶がないこと。古典履歴ごとに異なるクリーン線集合はよいが、本数の上限は変わらない。

2の証明：非零の途中Kraus作用を A_h とし、続きの作用を B_{h,k} とする。続きがトレース保存なので少なくとも一つの B_{h,k}A_h は合法部分空間上で非零。出力が等長写像 V のチャネルならChoi行列は階数1であり、正半定値のKraus外積の和ゆえ非零の B_{h,k}A_h は V のスカラー倍で、階数D。したがって rank(A_h)≥D。k本を未知入力によらずクリーンに保持する枝の量子空間の次元は2^(889−k)。古典だけに入力情報を送って上限を超えることはできない。基底ごとの確率的正答しか要求しない検証や、小さい合法枝を事前に指定したモジュールへは、この全域等長条件を付けずに適用しない。

下の有限体テストは840個の単位症候差を実際に構成（各側の最大重み35）、任意の差へ拡張する根拠は上記の行列可逆性。全回路のLean・Native・公式は未実施。

```javascript
const mul=(a,b)=>{let v=0;while(b){if(b&1)v^=a;b>>>=1;a<<=1;if(a&4096)a^=0x1053;}return v};
const pow=(a,n)=>{let b=1;while(n){if(n&1)b=mul(a,b);n>>>=1;a=mul(a,a);}return b;};
const n=70, A=Array.from({length:n},()=>new Uint16Array(n*2));
for(let k=0;k<n;k++){
 let x=k+1,a=x;
 for(let j=0;j<n;j++){A[j][k]=a;a=mul(a,x);}
 A[k][n+k]=1;
}
const O=A.map(r=>r.slice(0,n));
for(let k=0;k<n;k++){
 let idx=A.findIndex((r,i)=>i>=k&&r[k]);
 if(idx<0)throw Error("rank");
 [A[k],A[idx]]=[A[idx],A[k]];
 let p=pow(A[k][k],4094);for(let j=k;j<2*n;j++)A[k][j]=mul(p,A[k][j]);
 for(let i=0;i<n;i++)if(i!==k&&A[i][k]){
  let c=A[i][k];for(let j=k;j<2*n;j++)A[i][j]^=mul(c,A[k][j]);
 }
}
const F=A.map(r=>r.slice(n));
let maxL=0,maxR=0,nonzero=0;
for(let t=0;t<840;t++){
 const row=Math.floor(t/12),d=1<<(t%12);
 const coeff=F.map(r=>mul(r[row],d));
 let w=coeff.map(a=>Number(a!==0));maxL=Math.max(maxL,w.slice(0,35).reduce((a,b)=>a+b));
 maxR=Math.max(maxR,w.slice(35).reduce((a,b)=>a+b));
 for(let k=0;k<n;k++){
  let l=0,r=0;
  for(let j=0;j<35;j++)l^=mul(O[k][j],coeff[j]);
  for(let j=35;j<n;j++)r^=mul(O[k][j],coeff[j]);
  if((l^r)!==(k===row?d:0))throw Error("bad witness");
 }
 nonzero++;
}
let count=1n,top=1n,comb=1n,p=1n;
for(let i=1n;i<=35n;i++){comb=comb*(4096n-i)/i;p*=4095n;top=comb*p;count+=top;}
if(!((1n<<706n)<count&&count<(1n<<707n)))throw Error("cardinality");
console.log({nonzero,maxL,maxR,bitCount:count.toString(2).length,clean889:889-count.toString(2).length});
```
