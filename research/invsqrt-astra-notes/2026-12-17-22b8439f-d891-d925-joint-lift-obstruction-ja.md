# D891–925　6積の同時出力を変えても、符号の次数低下だけでは1 paid浮かない

2026-12-17 JST。比較親 [D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3) SHA-256 `22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68`、36Q、33一般角、平均6T、期待1,390.84375 paid、費用58,614.643456。**この候補は棄却、全回路改善0。** 新しいKMB・公式再実行・提出はない。PCは親を生成した [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) の宣言込みKMXで1始まり、命令直前。D851で既に軽くした後続加算の差は数え直さない。

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

## 1　固定していた出口を変える

[前報D874](https://github.com/corcondor/gvqcc/blob/83eb11438f165a7def20f99a06a4dac3b83934cc/research/invsqrt-astra-notes/2026-12-17-22b8439f-d867-d874-mixed-quartic-cubic-ja.md)では q30=F を保持したまま b1180 の CCX 3＋CCZ 1 を3 paidへ減らす必要条件を調べた。今回はL21587の入口から書込み先の値を変更。以下 + はXOR。

- L21587の (a,b,c,e,h,r,g)=(q16,q34,q21,q18,q1,q27,q9)。A=(e+r)(h+c+b)、B=(r+h)(1+h+g+A+a+e)、C=(c+B+A+r)(1+g+B+A+a)、K=(e+c+r)(h+a+c+b)、F=A+K。O=q14@21946。L21590/21600/21614 のA,B,Cを作り、L21707/21741/21773の3積から最終の O と補助 t を一緒に生成する。前の3積だけを固定。q30@21829=C+A、q15@21829=B+AのHMRはb1178,b1179、gはL21945 HMR q9 b1180、残る t はL21958のSWAP後にq30、最後L22120 HMR q30 b5934。
- 旧Fではなく、まず t=A またはK。例えばL21773のターゲット q15→q7 とし、その前に CX q15 q7 を入れL21779のCXを除けば、元の q7 へのFの寄与を保って q15 にAが残る。これは後段の全符号の証明まで済んだ回路ではない。
- さらに t₁=A+(a+b+c)(e+h)、t₂=A+(c+e)(c+h)。γ(i)を (a,b,c,e,h,r,g,A,B,C) の下位ビットからのマスク、η(i) はその先頭に定数1を加えたものとする。全合法入力で
```
O = γ(89)γ(701) + γ(400)γ(751) + (a+b+c)(e+h) + η(1966)
  = γ(65)γ(677) + γ(392)γ(751) + (c+e)(c+h) + η(1926).
```
  最初の2積を空いたq7へ、Aを読むアフィン項まで済ませてから q15=A に最後の積を直接加える。q7への最後の積は t と余分なAのXORで渡す。計6積、旧3本を残した残り3本の式が変わる。tは入力の2次で最後のHMRは無料補正可能、B+Aはg,t,Oの生存中にQ₂、C+AはさらにB+Aを使えばQ₂。以前に確定したビットの係数は別であり、ここでは全て0の履歴でも通る必要条件を問う。
- 2次のマスク表記では t₁=307980、t₂=275072＋線形項c（(a,b,c,e,h,r,O) の2点組を辞書順、下位から）。入口のアフィン張りが同じなので判定は線形項を除く。b1180=1でL21964/21975/21987/22018の4 paidを1つ減らせば発火時1、無追加・全履歴に移植可能な場合だけ期待0.5。**実現していない。**

## 2　何を棄却できるか

前報の9,435ラベル、全3,133,452入力の生履歴 b1180=1・他の生ビット0で測定符号 g を対象にした。VはL21988の (q1,q16,q18,q21,q27,q34,q14,q5,q35,q23,t)。後段で支払える緩和辞書として、A,Kは前報のH（47状態の任意関数を含む）、t₁,t₂は f=b534+2b2713=0 のD851の b1180=0,1 両方のE生成の Q₂ と後段Wの同時生存Z/CZの和 H₀。後者は2枝の差を同じ式に出せるようにした緩和。両者とも V の外の新しい非線形線、測定の時刻・基底変更や追加の時刻での補正を排除しない。

### A,K を残す場合

g は Q₄(V)+H の外。前報の5次主部の5平面Πに属する全ての非零方向 α は、g∈H+Q₄+αQ₄ を満たす。11方向の非零2,047個を調べ、可能な992本がちょうど U＼N になった。Uは H₁=(1,2,4,8,384) と N=(0x15,0x21,0x49,0x38f,α₀) の直和、α₀は A:0x408、K:0x400（マスクはV順）。従ってΠは H₁→N の線形写像のグラフ。全5平面3,548,836,819でなく **2²⁵=33,554,432** を各々検査すればよい。

- 5次＋4次投影 A:25、K:532。11方向へ戻した4次係数の全持上げは A:34,816（混合階数全て4以上）、K:2,064,096件が階数4以上、288件が3、そのうち前報§2の形は2件。
- 後者はID 4540/4679、係数 2144945389490680 / 15565747469533895345。前報§3の強制3次で両者とも階数 528→529 で棄却。固定4辞書では 266→267、266→267、266→267、265→266。別符号の診断が出力されるが、ここでは g (tag0_1,tag1_1) のみ数えた。

### t₁,t₂ を残す場合

**gがQ₄+H₀に落ちる**ので、5平面の前提を置けなくなる。逆にアフィン積2個と最終符号1個、またはそれより緩い3 paidで5つの主方向が独立な場合と縮退した場合に分ける。前報の3形の展開を使う。5方向の空間Πの外にN成分がある4次は、必ずΛ³Π×Nで、行列階数は高々3。自由な符号Q₂(入口,中間積)も含む。

1. 独立5方向。vを V の q5,q35 を q5+q35 にまとめた10方向、d=q5とし E=H₀+Q₃(V)+dQ₃(v)。vの233点の任意関数と、そのd倍はEを法としてそれぞれ69,74次元（t₁）、69,76次元（t₂）、和143,145で交わりなし。Πのvへの射影が5次元なら、その5平面の4次制約をdなしで先に判定できる。全109,221,651件ずつを二進既約階段形で列挙し64ビット線形像で4,213 / 2,376件。各5平面の5行にdを加える候補の差はEを法としてd×4行の積の線形和。全件でその核0。元のVへ戻した完全な持上げ可は266 / 209平面、係数17,472 / 14,400件が**全て階数4以上**。射影が4次元ならΠはdを含み、d×4行の積がEに入る必要がある。53,743,987平面ずつのうち88,610 / 63,757。dを除く側でΛ³Π×vがgを含むものは双方0。
2. 主方向が4次元以下。Πの次元が4なら、5重積自体の4次はΛ⁴Π。その他の4次にはΠ内の3方向が必要で、それらの3形式の張りは高々3次元。4次元の3形式は全て分解可能で、対応する高々3枚の超平面には共通の非零方向 α がある。Πが3次元以下なら同じ必要条件が直ちに従う。1個のデータ積と複数CCZの場合の4次にも、その積の2方向が共通。よって必ず g∈H₀+Q₃(V)+αQ₃(V)。可能なαは v,d 順で [478] / [287,325,388,992] のみ。さらにαを除いた10次元で、ある3平面Sについて **g∈H₀+Q₃(V)+α(Λ²S)V** が必要。各αで6,347,715平面を調べ通過0。全てGF(2)に線形な低64ビット検査で棄却するため、通り抜けはあっても真解を消さない。

新たに得たものは3 paid以下のこの限定された符号合成に対する棄却法。KMB全体の下界でもLean型検査済みの定理でもない。次は固定したgの測定位置を外し、隣の加算の生成・最終読取りと交差する形で再検討する。

## 3　再現コード

Linux、Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、g++ -O3 -std=c++17、乱数なし。D553を strict_d553.kmb に置く。前報の strict_d874r.py と strict_d873.cpp を再利用。下の2つのPython断片と4つのC++ソースは末尾1LFで保存。前の段のログから途中再開可。集約した D924 の4表は実ランの入力と行比較（470/470, 468/468, 5/5, 468/468一致）。集約 D925 は保存した候補行に対して位相持上げを独立再生し、形・階数を照合。主な CPU 秒 D901 75.09、D916 328.05、D920 10.85、D922 0.96、D924 5.06、D925 8.85。コンパイルやファイル保存時間は別。

```sh
export OPENBLAS_NUM_THREADS=1
python - <<'PY'
from pathlib import Path
p=Path('strict_d874r.py').read_text().split('mode=sys.')[0]
z=p+'\n'+Path('d924_tail.py').read_text().strip('\n')+'\n\n'
Path('strict_d924.py').write_text(z)
w=z.split('for t in [A,K]:')[0]+'\n'+z[z.index('Vt=['):z.index('for nm in [307980')]
Path('strict_d925.py').write_text(w+Path('d925_tail.py').read_text().strip('\n')+'\n\n')
PY
for i in 873 901 916 920 922; do g++ -O3 -std=c++17 strict_d$i.cpp -o d$i; done
python -Bu strict_d924.py >strict_d924.log
./d901 <strict_d924.log >strict_d901.log
sed 's/^tbl915 /table /' strict_d924.log | ./d916 >strict_d916.log
sed 's/^tbl919 /table /' strict_d924.log | ./d920
sed 's/^tbl921 /table /' strict_d924.log | ./d922
python -Bu strict_d925.py >strict_d925.log
./d873 <strict_d925.log >strict_d903.log
grep '^SUMMARY ' strict_d903.log
python -Bu strict_d925.py | grep -E '^(K |fixed )'
```

SHA-256（実行ファイルではなくソース）:
```
7aa3fe684ba63c9f84bbfd00f4db461fc8eb42053733598b4c3194d3e6fb7508  strict_d924.py
47a84e8f016210abd012529ae05d28f96f732934f3cee58cb7875fa21f96081a  strict_d925.py
bb4d12c3d86cc322d116ead4281e8d0fb8a46c983157d98779cdbeb94e26d6bd  strict_d901.cpp
b63777a09f1acd3338ed9986d32777d0dae9880e635d595c85d3f8a2ededce00  strict_d916.cpp
6ebfca16098f0a8424f93171f9b3a256e8b1135643d8b81af8bbb403ced0bca4  strict_d920.cpp
bf213abc26fb2e171c697aae402d886ff2c2dc6664ede2914f1b445730276876  strict_d922.cpp
```

### d924_tail.py

```python
T0=[cp(D[21945][9]),cp(D[21946][7]),cp(D[21829][15]),cp(D[21829][30])]
Tx=sets(T0)
G6=cp(D[21988][35])
ZZ=[M,a,b,c,e,h,r,O,Qx[8],Qx[13],Qx[14]]
JZ=[Qx[0]]+list(Eroom(arrs[0,1]).values())
VV=[M]+[v for k,v in zip(qL,V[1:])if k!=30]

A=(e^r)&(h^c^b)
K=(e^c^r)&(h^a^c^b)
assert A^K==T0[1]
L6=[A,T0[2]^A,T0[3]^A]
g=T0[0]
D0=(h^g^L6[1]^r^L6[2])&(g^a^e^c^r)
E0=(T0[2]^e^c)&(h^A^r^b)
assert O==D0^E0^b^e^L6[1]^T0[1]
L6+=[D0,E0,K]
AB=sets([g]+L6)

TT=[T0[0],T0[2],T0[3]]
Xt=sets(TT)

def support(V):return len(set(sum((np.unpackbits(np.frombuffer(t.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<i for i,t in enumerate(V[1:])))))
def squash(V,r,targets):
 C={};F=[]
 for inds in combinations(range(1,len(V)),5):
  val=reduce(and_,[V[k] for k in inds])
  v=red(r,val)
  if v:
   C[tuple(i-1 for i in inds)]=v
  F.append(v)
 B=le(F)[0];L=[(k.bit_length()-1)for y,k in B.values()]
 def cmp(v):
  z=solve(B,v)
  if z==None:return 
  return sum((z>>q&1)<<j for j,q in enumerate(L))
 return {k:cmp(v)for k,v in C.items()},[cmp(red(r,t))for t in targets],len(B)
def good(V,ctl,targets):
 r=le(Q(V,4)+ctl)[0]
 D,Z,k=squash(V,r,targets);m=len(V)-1
 print('dims',m,len(r),k,'goal',len(Z))
 import itertools
 # compute projection subspace under ℓ Q3
 d=[[]for i in range(m)]
 for inds in combinations(range(m),4):
  for j in range(m):d[j].append(D.get(tuple(sorted(inds+(j,))),0))
 G=[[]for z in Z]
 for i in range(1,1<<m):
  r=le([reduce(xor,w) for w in zip(*[d[j]for j in loc(i)])])[0]
  for j,v in enumerate(Z):
   if v!=None and solve(r,v)!=None:G[j].append(i)
 print('surv',[len(g0)for g0 in G])
 for j,s in enumerate(G):
  if len(s)<0:print('small',j,s[:20])
 return D,Z,G

def field(t):
 v=VV+[t]
 N0=[0x15,0x21,0x49,0x38f,0x408 if t==A else 0x400]
 H0=[1,2,4,8,384]
 assert len(le(N0+H0)[0])==10
 e0=[expr(k,v[1:])for k in H0+N0]
 u=[M]+e0;S=sets(e0)
 return v,u,S


for t in [A,K]:
 v,u1,sv=field(t)
 _,_,Gn=good(v,HL,[g])
 assert len(Gn[0])==992 and set(Gn[0])==set(sets([1,2,4,8,384,0x15,0x21,0x49,0x38f,0x408 if t==A else 0x400]))-set(sets([0x15,0x21,0x49,0x38f,0x408 if t==A else 0x400]))
def tab(tag,t,hl):
 v,u,S=field(t)
 r=le(hl+Q(v,3)+[v[8]&s for s in Q(u,3)])[0]
 ucode=sum((np.unpackbits(np.frombuffer(w.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<i for i,w in enumerate(u[1:])))
 pts,ix,iv=np.unique(ucode,return_index=True,return_inverse=True)
 R4=[red(r,x)for x in Q(u,4)]
 R5=[red(r,x)for x in Q(u,5)]
 T=[red(r,pack(iv==k))for k in range(len(pts))]
 R=le(R4+[red(r,g)]+T)[0]
 def cmp(z):
  s=solve(R,z);assert s!=None
  return sum((s>>(j.bit_length()-1)&1)<<i for i,(_,j)in enumerate(R.values()))
 JJ=[cmp(red(r,x))for x in Xt[1:]]
 Y=JJ[0]
 print('quartic',tag,len(pts),len(le(R4)[0]),len(R),len(le(R5)[0]),*[hex(i)for i in JJ])
 for k,z in enumerate(T):print(pts[k],hex(cmp(z)))
 print('fifth',[(z,hex(cmp(red(r,reduce(and_,[u[i+1]for i in z]))))) for z in combinations(range(10),5)if cmp(red(r,reduce(and_,[u[i+1]for i in z])))>>(Y.bit_length()-1)])
for tag,t in enumerate([A,K]):tab(tag,t,HL)
print("seconds",time.process_time()-start_cpu,time.monotonic()-start)

Vt=[a,b,c,e,h,r,O];PS=[M]+Vt[:-1]+[g]+L6[:3]
zc={nm:expr(nm,[s&t for s,t in combinations(Vt,2)])for nm in (307980,275072)}
for nm,y0,z0,l0,n0,xf,m0 in [(307980,89,701,400,751,1966,(a^b^c)&(e^h)),(275072,65,677,392,751,1926,(c^e)&(c^h))]:
 def prod(x,y):return expr(x,PS[1:])&expr(y,PS[1:])
 assert prod(y0,z0)^prod(l0,n0)^m0^expr(xf,PS)==O
 assert A^m0^zc[nm] in sets([M]+Vt)
 assert solve(le(Q2([M]+Vt+[g,zc[nm]]))[0],T0[2])!=None
 assert solve(le(Q2([M]+Vt+[g,zc[nm],T0[2]]))[0],T0[3])!=None
sub=[Q2([Qx[0]]+list(Eroom(arrs[f,1]).values()))+lateHL for f in range(4)]
Vx=VV[:8]+[VV[8]^VV[9],VV[10]]
def qclass(V,HL,dg):return le(HL+Q(V,dg))[0]

h0=sub[0]+Q2([Qx[0]]+list(Eroom(arrs[0,0]).values()))
for nm in [307980,275072]:
 t=zc[nm]
 v=Vx+[t]+[VV[8]]
 H=le(Q(v,3)+h0)[0]
 E=[reduce(and_,s0)for s0 in combinations(v[1:],3)]
 comp=[[red(H,z&y)for z in E]for y in v[1:]]
 vals=[]
 y=red(H,g)
 for i in range(1,2048):
  S0=[reduce(xor,vv)for vv in zip(*[comp[q]for q in loc(i)])]
  if solve(le(S0)[0],y)!=None:vals.append(i)
 pp=set(vals)
 pairs=[(i,j)for i in vals for j in vals if i<j<i^j and (i^j)in pp]
 print(nm,len(H),len(vals),vals[:20],len(pairs))

def setup(name,t):
 v=Vx+[t];vv=v+[VV[8]]
 h0=sub[0]+Q2([Qx[0]]+list(Eroom(arrs[0,0]).values()))
 E=le(h0+Q(vv,3)+[VV[8]&z for z in Q(v,3)])[0]
 ucode=sum((np.unpackbits(np.frombuffer(w.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<i for i,w in enumerate(v[1:])))
 pts,ix,iv=np.unique(ucode,return_index=True,return_inverse=True)
 assert len(pts)==233
 Q4=[red(E,x)for x in Q(v,4)]
 T=[red(E,pack(iv==i))for i in range(len(pts))]
 R=le(Q4+T)[0]
 def cmp(z):
  s=solve(R,z);assert s!=None
  return sum((s>>(j.bit_length()-1)&1)<<i for i,(_,j)in enumerate(R.values()))
 print("tbl915",name,len(pts),len(R),len(le(Q4)[0]),hex(cmp(red(E,g))))
 for i,z in enumerate(T):print(pts[i],hex(cmp(z)))
for name in (307980,275072):setup(name,zc[name])
print("cpu",time.process_time()-start_cpu)

def triples(nm,a0):
 v=Vx+[zc[nm]]+[VV[8]]
 H=le(Q(v,3)+h0)[0]
 t=expr(a0,v[1:])
 hv=[v[i+1] for i in range(11)if (1<<i)!=(a0&-a0)]
 F=[red(H,t&x&y&z)for x,y,z in combinations(hv,3)]
 R=le(F)[0];v0=red(H,g)
 def cmp(z):
  s=solve(R,z);assert s!=None
  return sum((s>>(j.bit_length()-1)&1)<<i for i,(_,j)in enumerate(R.values()))
 print("tbl919",nm,a0,len(R),hex(cmp(v0)),*(hex(cmp(z))for z in F))
for tag,normals in [(307980,[478]),(275072,[287,325,388,992])]:
 for alpha in normals:triples(tag,alpha)


def setup(name,t):
 v=Vx+[t];vv=v+[VV[8]]
 h0=sub[0]+Q2([Qx[0]]+list(Eroom(arrs[0,0]).values()))
 E=le(h0+Q(vv,3)+[VV[8]&z for z in Q(v,3)])[0]
 ucode=sum((np.unpackbits(np.frombuffer(w.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<i for i,w in enumerate(v[1:])))
 pts,ix,iv=np.unique(ucode,return_index=True,return_inverse=True)
 assert len(pts)==233
 Q4=[red(E,x)for x in Q(v,4)]
 T=[red(E,pack(iv==i))for i in range(len(pts))]
 D5=[red(E,VV[8]&pack(iv==i)) for i in range(len(pts))]
 R1=le(Q4+T)[0]
 R2=le(D5)[0]
 R=le(Q4+T+D5)[0]
 print("ranks",name,len(R1),len(R2),len(R))
 assert len(R)==len(R1)+len(R2)
 def cmp(z):
  s=solve(R,z);assert s!=None
  return sum((s>>(j.bit_length()-1)&1)<<i for i,(_,j)in enumerate(R.values()))
 print("tbl921",name,len(pts),len(R1),len(R2),hex(cmp(red(E,g))))
 for i,z in enumerate(T):print(pts[i],hex(cmp(z)),hex(cmp(D5[i])>>len(R1)))
for name in (307980,275072):setup(name,zc[name])
print("cpu",time.process_time()-start_cpu)
```

### d925_tail.py

```python
def process(tag,t,HL):
 v,u,S=field(t)
 Vfull=u+[v[8]]
 R=le(HL+Q(Vfull,3))[0]
 LFT=[]
 def reduce1(y):return red(R,y)
 cm=[pack(i2==i)for i in range(465)]
 # i2 determined by F, includes A and K as they are functions of a,b,c,e,h,r
 vf=[pack(np.unpackbits(np.frombuffer(z.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m][i1])for z in Vfull]
 codes=[reduce1(w)for w in cm]
 ct=[sets(codes[i:i+8])for i in range(0,len(codes),8)]
 def syn(y):return reduce(xor,(ct[i][v0]for i,v0 in enumerate(y.to_bytes(59,'little'))if v0),0)
 def sy(a):
  return syn(a)
 W0=sets(vf[1:])
 hist=Counter()
 for i0,line in enumerate(open("strict_d901.log")):
  if not line.startswith("HIT "):continue
  f,ig,*k=map(int,line.split()[1:])
  if f!=tag:continue
  w0=k[:5]
  w=[W0[z]for z in w0]
  E=vf[6:]
  target=reduce1(Xt[ig])^sy(reduce(and_,w))
  Q4=[sy(reduce(and_,s))for s in combinations(w,4)]+[sy(reduce(and_,s)&u0)for s in combinations(w,3)for u0 in E]
  B,K0=le(Q4)
  val=solve(B,target)
  hist[ig,val!=None]+=1
  if val!=None:print("LIFT","tag"+str(tag)+"_"+str(ig),i0,val,*K0)
 print('COUNTS',tag,hist,time.process_time()-start_cpu,time.monotonic()-start)
for tag,t in enumerate([A,K]):process(tag,t,HL)
def dual(u1,u2):
 n=0
 for k0,L0 in enumerate(combinations(range(5),3)):
  i,jj=sorted(set(range(5))-set(L0))
  n^=(((u1>>i&u2>>jj)^(u1>>jj&u2>>i))&1)<<k0
 return n
Udual={dual(i,jj):(i,jj)for i,jj in combinations(range(1,32),2)if i^jj>jj}
assert len(Udual)==155
def ann(W):return [k for k in range(1,32)if all((k&w0).bit_count()%2==0 for w0 in W)]
def hodge(t):
 D0=sets(reducebasis(t))
 S=[i for i in D0 if i in Udual]
 assert len(S)==4
 q=reduce(xor,S)
 assert q in S
 U1=Udual[q]; W1=reducebasis([v for i in S if i!=q for v in Udual[i]])
 assert len(W1)==3
 U=ann(W1)
 W=ann(U1)
 assert len(U)==3 and len(W)==7
 back={0:0}
 for L0 in W:
  k1,k2,k3=ann([U[0],U[1],L0])
  back[dual(k1,k2)]=L0
 outA,outW=0,[]
 for n,s in enumerate(t):
  if s not in back:s^=q;outA^=1<<n
  outW.append(back[s])
 return outA,outW,U,W

pics=open("strict_d901.log").read().splitlines()
for line in open('strict_d903.log') if Path('strict_d903.log').is_file() else []:
 if not line.startswith('SHAPE tag1_1 '):continue
 k0,zz,rank0,bcode=map(int,line.split()[2:]);assert rank0==3
 f,ig,*w0=map(int,pics[k0].split()[1:])
 v,u,S=field(K)
 w=[S[i]for i in w0[:5]]
 E=u[6:]+[v[8]]
 tg=zz>>5
 lhs=[sum((tg>>(6*y+j0)&1)<<y for y in range(10))for j0 in range(6)]
 am,wl,U,W0=hodge(lhs)
 A0=expr(am,E)
 Lmix=reduce(xor,[expr(k,w)&v0 for k,v0 in zip(wl,E)])
 P=expr(U[0],w)&expr(U[1],w)
 wq=[expr(k,w)for k in W0[:2]];z=reduce(and_,wq)
 k2=expr(next(k for k in W0 if k not in [*W0[:2],W0[0]^W0[1]]),w)
 q4=[reduce(and_,s0)for s0 in combinations(w,4)]
 v0=g^reduce(and_,w)^expr(zz&31,q4)^(P&Lmix)^(A0&k2&z)^(A0&Lmix)
 cc=Q2(v)+[a0&b0&c0 for a0,b0 in combinations(w,2)for c0 in v[1:]]
 print('K',k0,zz,am,wl, U,W0,rr(HL+cc,v0),rr(HL+Q(v,3),v0))
 print('fixed',[rr(Q2([Qx[0]]+list(Eroom(arrs[k,1]).values()))+lateHL+cc,v0) for k in range(4)])

def process(tag,t,HL):
 v=Vx+[t];Vfull=v+[VV[8]]
 E0=HL+Q(Vfull,3)+[VV[8]&q0 for q0 in Q(v,3)]
 E1=E0+Q(v,4);E2=E0+[VV[8]&q0 for q0 in Q(v,4)]
 print("joint",tag,[len(le(l)[0])for l in (E0,E1,E2,E1+E2)])
 R=le(HL+Q(Vfull,3))[0]
 LFT=[]
 def reduce1(y):return red(R,y)
 cm=[pack(i2==i)for i in range(465)]
 # i2 determined by F, includes A and K as they are functions of a,b,c,e,h,r
 vf=[pack(np.unpackbits(np.frombuffer(z.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m][i1])for z in Vfull]
 codes=[reduce1(w)for w in cm]
 ct=[sets(codes[i:i+8])for i in range(0,len(codes),8)]
 def syn(y):return reduce(xor,(ct[i][v0]for i,v0 in enumerate(y.to_bytes(59,'little'))if v0),0)
 def sy(a):
  return syn(a)
 W0=sets(vf[1:])
 Raux=le(E0)[0]
 codes2=[red(Raux,w0&VV[8])for w0 in cm]
 c2=[sets(codes2[i:i+8])for i in range(0,len(codes2),8)]
 def sy2(y):return reduce(xor,(c2[i][v0]for i,v0 in enumerate(y.to_bytes(59,'little'))if v0),0)
 hist=Counter();nlift=0;nn=Counter()
 for i0,line in enumerate(open("strict_d916.log")):
  if not line.startswith("HIT "):continue
  f,*k=map(int,line.split()[1:]);ig=1
  if f!=tag:continue
  w0=k[:5]
  wn=[W0[z]for z in w0]
  E=[vf[p0+1]for p0 in range(11)if 1<<p0 not in [z&-z for z in w0]];assert len(E)==6
  vv0=[sy2(reduce(and_,wn[:k]+wn[k+1:]))for k in range(5)]
  l0=sets(le(vv0)[1]);nn[len(l0)]+=1
  for shift in l0:

   nlift+=1
   w=[pc^(vf[-1] if shift>>k&1 else 0)for k,pc in enumerate(wn)]
   target=reduce1(Xt[ig])^sy(reduce(and_,w))
   Q4=[sy(reduce(and_,s))for s in combinations(w,4)]+[sy(reduce(and_,s)&u0)for s in combinations(w,3)for u0 in E]
   B,K0=le(Q4)
   val=solve(B,target)
   hist[ig,val!=None]+=1
   if val!=None:print("LIFT","tag"+str(tag)+"_"+str(ig),i0*32+shift,val,*K0)
 print('SHIFTS',tag,nlift,nn)
 print('COUNTS',tag,hist,time.process_time()-start_cpu,time.monotonic()-start)

for tag in (307980,275072):
 if 'DONE '+str(tag)+' 'in open('strict_d916.log').read():process(tag,zc[tag],h0)
```

### strict_d901.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;
struct T {
 L w[4];
 T operator&(const T& o)const {return {w[0]&o.w[0],w[1]&o.w[1],w[2]&o.w[2],w[3]&o.w[3]};}
};
L r[233],goal[8];
T vars[1024],fifth;
L tab8[30][256];
int piv[5],fl[40],fi[40],code[5],other[5];
T row[5],p0[5][5];
L total=0,passed=0,fine=0,hm[58];
inline int odd(T x){return __builtin_parityll((x.w[0]&fifth.w[0])^(x.w[1]&fifth.w[1])^(x.w[2]&fifth.w[2])^(x.w[3]&fifth.w[3]));}
inline L values(T x){
 L v=0;
 for(int k=0;k<4;k++){L w=x.w[k];while(w){v^=r[(k<<6)+__builtin_ctzll(w)];w&=w-1;}}
 return v;
}
struct Basis{
 L h[64],mask=0;
 inline void add(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else {mask|=1ULL<<t;h[t]=x;return;}}
 }
 inline bool has(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else return false;}
  return true;
 }
};

int counts[8];
L rows[6][36],Z[35];
void tst(int tag, int idx){
 T R[5];for(int i=0;i<4;i++){code[i]=(1<<i)|((idx>>(i*5)&31)<<5);R[i]=vars[code[i]];}
 T cube[4];T quad=R[0]&R[1]&R[2]&R[3];
 Basis stat;
 stat.add(values(quad));
 int n=0;
 for(int i=0;i<4;i++){
  cube[i]=R[(i+1)&3]&R[(i+2)&3]&R[(i+3)&3];
  for(int j=0;j<5;j++)stat.add(values(cube[i]&vars[32<<j]));
 }
 // linear contribution of each fifth row argument. For P^3N with two N directions reduce counting redundancies.
 for(int i=0;i<6;i++){
  T w=vars[16<<i];
  rows[i][0]=values(quad&w);
  for(int j=0;j<4;j++)rows[i][j+1]=values(cube[j]&w);
 }
 n=5;
 for(int j=1;j<4;j++)for(int k=0;k<j;k++){
  T z=R[j]&R[k];
  for(int a=0;a<5;a++){
   T w=z&vars[32<<a];
   rows[0][n+a]=values(w&vars[16]);
   rows[1+a][n+a]=0;
   for(int b=0;b<a;b++)rows[1+b][n+a]=rows[1+a][n+b]=values(w&vars[32<<b]);
  }
  n+=5;
 }
 assert(n==35);
 for(int j=0;j<35;j++)Z[j]=rows[0][j];
 for(int i=0;i<32;i++){
  if(i){int b=1+__builtin_ctz(i);for(int j=0;j<35;j++)Z[j]^=rows[b][j];}
  Basis tmp=stat;for(int j=1;j<35;j++)tmp.add(Z[j]);
  for(int k:{1,2,5,6})if(tmp.has(goal[k]^Z[0])){
   counts[k]++;
   code[4]=16|((i^(i>>1))<<5);
   cout<<"HIT "<<tag<<" "<<k;for(int j=0;j<5;j++)cout<<" "<<code[j];cout<<" "<<__builtin_popcountll(tmp.mask)<<"\n";
  }
 }
}
L parse(string s){
 L z=0;for(auto c:s.substr(2))z=(z<<4)+(c<'a'?c-'0':10+c-'a');return z;
}
int main(){
 for(int tag=0;tag<2;tag++){
  string s;while(cin>>s&&s!="quartic");int ti,m,q,nn,hh;cin>>ti>>m>>q>>nn>>hh;assert(ti==tag&&m==233&&q+1==nn&&nn==hh);
  for(int i=1;i<=7;i++){cin>>s;goal[i]=parse(s);}
  memset(vars,0,sizeof(vars));
  for(int k=0;k<233;k++){int x;cin>>x>>s;assert(cin.good());r[k]=parse(s);for(int i=0;i<1024;i++)if(__builtin_parity(x&i))vars[i].w[k/64]|=1ULL<<(k%64);}
  memset(counts,0,sizeof(counts));
  for(int i=0;i<(1<<20);i++){
   tst(tag,i);
   if(i%65536==65535)cout<<"progress "<<tag<<" "<<(i+1)*32<<" "<<clock()/1.e6<<endl;
  }
  cout<<"DONE "<<tag;for(int k:{1,2,5,6})cout<<" "<<k<<":"<<counts[k];cout<<" cpu "<<clock()/1.e6<<endl;
 }
}
```

### strict_d916.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;
struct T {
 L w[4];
 T operator&(const T& o)const {return {w[0]&o.w[0],w[1]&o.w[1],w[2]&o.w[2],w[3]&o.w[3]};}
};
L r[233],goal[8];
T vars[1024],fifth;
L tab8[30][256];
int piv[5],fl[40],fi[40],code[5],other[5];
T row[5],p0[5][5];
L total=0,passed=0,fine=0,hm[58];
inline int odd(T x){return __builtin_parityll((x.w[0]&fifth.w[0])^(x.w[1]&fifth.w[1])^(x.w[2]&fifth.w[2])^(x.w[3]&fifth.w[3]));}
inline L values(T x){
 L v=0;
 for(int k=0;k<4;k++){L w=x.w[k];while(w){v^=r[(k<<6)+__builtin_ctzll(w)];w&=w-1;}}
 return v;
}
struct Basis{
 L h[64],mask=0;
 inline void add(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else {mask|=1ULL<<t;h[t]=x;return;}}
 }
 inline bool has(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else return false;}
  return true;
 }
};


int counts[8],idx[5],sx[5],seq[5][32],nb[5],tag;
long long trials=0;
L rows[6][36],Z[35];
void tst(){
 T R[4];for(int i=0;i<4;i++)R[i]=vars[code[i]];
 T quad=R[0]&R[1]&R[2]&R[3];
 Basis stat;stat.add(values(quad));
 for(int i=0;i<4;i++){
  T k=R[(i+1)&3]&R[(i+2)&3]&R[(i+3)&3];
  for(int j=0;j<5;j++)stat.add(values(k&vars[nb[j]]));
  for(int j=0;j<6;j++)rows[j][1+i]=values(k&vars[j?nb[j-1]:(1<<idx[4])]);
 }
 int n=5;
 for(int i=0;i<6;i++)rows[i][0]=values(quad&vars[i?nb[i-1]:(1<<idx[4])]);
 for(int j=1;j<4;j++)for(int k=0;k<j;k++){
  T z=R[j]&R[k];
  for(int a=0;a<5;a++){
   T w=z&vars[nb[a]];
   rows[0][n+a]=values(w&vars[1<<idx[4]]);
   rows[1+a][n+a]=0;
   for(int b=0;b<a;b++)rows[1+b][n+a]=rows[1+a][n+b]=values(w&vars[nb[b]]);
  }
  n+=5;
 }
 for(int j=0;j<35;j++)Z[j]=rows[0][j];
 int base=(idx[4]);
 for(int i=0;i<sx[4];i++){
  if(i){int b=1+base+__builtin_ctz(i);for(int j=0;j<35;j++)Z[j]^=rows[b][j];}
  Basis tmp=stat;for(int j=1;j<35;j++)tmp.add(Z[j]);
  if(tmp.has(goal[0]^Z[0])){
   counts[0]++;
   code[4]=seq[4][i];
   cout<<"HIT "<<tag;for(int j=0;j<5;j++)cout<<" "<<code[j];cout<<" "<<__builtin_popcountll(tmp.mask)<<"\n";
  }
 }
 trials+=sx[4];
}
void plans(int k){
 if(k<5){
  for(int i=(k?idx[k==1?4:k-2]+1:0);i<6+k;i++){idx[k==0?4:k-1]=i;plans(k+1);}
  return;
 }
 int l=0;
 for(int i=0;i<10;i++)if(find(idx,idx+5,i)==idx+5)nb[l++]=1<<i;
 assert(l==5);
 for(int i=0;i<5;i++){
  int sk=0;while(sk<5&&nb[sk]<(1<<idx[i]))sk++;
  sx[i]=1<<(5-sk);seq[i][0]=1<<idx[i];
  for(int j=1;j<sx[i];j++)seq[i][j]=seq[i][j-1]^nb[sk+__builtin_ctz(j)];
 }
 int nt=sx[0]*sx[1]*sx[2]*sx[3];
 for(int i=0;i<nt;i++){
  int n=i;
  for(int j=0;j<4;j++){code[j]=seq[j][n&(sx[j]-1)];n/=sx[j];}
  tst();
 }
 if(nt>=32768)cout<<"progress "<<tag<<" "<<trials<<" "<<clock()/1.e6<<" hits "<<counts[0]<<endl;
}
L parse(string s){
 __uint128_t z=0;for(auto c:s.substr(2))z=(z<<4)+(c<'a'?c-'0':10+c-'a');
 L h[8]={0x547ce6144383734aULL,0x465d08e9148f2e5bULL,0x6057ed939245a65bULL,0x3bb7ced6a658e294ULL,0x450609f706f158d0ULL,0xbd21118084eb5fdeULL};
 L y=z;for(int i=0;i<6;i++)if((z>>(64+i))&1)y^=h[i];
 return y;
}
int main(){
 for(int q=0;q<2;q++){
  string s;while(cin>>s&&s!="table");int m,nn,hh;cin>>tag>>m>>nn>>hh>>s;assert(m==233&&nn==hh&&nn==69);
  goal[0]=parse(s);
  memset(vars,0,sizeof(vars));
  for(int k=0;k<233;k++){int x;cin>>x>>s;assert(cin.good());r[k]=parse(s);for(int i=0;i<1024;i++)if(__builtin_parity(x&i))vars[i].w[k/64]|=1ULL<<(k%64);}
  memset(counts,0,sizeof(counts));trials=0;plans(0);
  cout<<"DONE "<<tag<<" "<<trials<<" "<<counts[0]<<" cpu "<<clock()/1.e6<<endl;
  assert(trials==109221651);
 }
}
```

### strict_d920.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;
L table[1024][10][10];
struct Basis{
 L h[64],mask=0;
 inline void add(L x){while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else {mask|=1ULL<<t;h[t]=x;return;}}}
 inline bool has(L x){while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else return false;}return true;}
};
L parse(string s){
 __uint128_t z=0;for(auto c:s.substr(2))z=(z<<4)+(c<'a'?c-'0':10+c-'a');
 L v=z;for(int i=0;i<36;i++)if((z>>(64+i))&1)v^=0x54548abc4756369dULL*(i+781)^(0x9876451238adef19ULL>>(i+1));
 return v;
}
L val(int a,int b,int c){
 L out=0;
 for(int i=b;i;i&=i-1)for(int j=c;j;j&=j-1)out^=table[a][__builtin_ctz(i)][__builtin_ctz(j)];
 return out;
}
int main(){
 string s;int nm,tag,rank;
 while(cin>>s)if(s=="table"){
  cin>>nm>>tag>>rank>>s;L goal=parse(s);
  memset(table,0,sizeof(table));
  for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){
   cin>>s;L h=parse(s);
   int ps[]={i,j,k};
   do{table[1<<ps[0]][ps[1]][ps[2]]=h;}while(next_permutation(ps,ps+3));
  }
  for(int y=1;y<1024;y++)if(y&(y-1))for(int i=0;i<10;i++)for(int j=0;j<10;j++)table[y][i][j]=table[y&(y-1)][i][j]^table[y&-y][i][j];
  int cnt=0,surv=0;
  for(int x=0;x<8;x++)for(int y=x+1;y<9;y++)for(int z=y+1;z<10;z++){
   int nb[7],l=0;
   for(int i=0;i<10;i++)if(i!=x&&i!=y&&i!=z)nb[l++]=i;
   auto rows=[&](int p){vector<int>s={1<<p};for(int j:nb)if(j>p){int n=s.size();for(int i=0;i<n;i++)s.push_back(s[i]^(1<<j));}return s;};
   for(int u:rows(y))for(int v:rows(z)){
    Basis H;
    for(int j:nb)H.add(val(u,v,1<<j));
    L t[8][15];
    for(int j=0;j<8;j++){
      int k=(j?nb[j-1]:x);
      t[j][0]=val(u,v,1<<k);
      for(int i=0;i<7;i++){
       t[j][i+1]=table[u][k][nb[i]];t[j][i+8]=table[v][k][nb[i]];
      }
    }
    int m=1<< (7-x),r=1<<x;
    for(int j=0;j<m;j++){
     if(j){int bit=x+__builtin_ctz(j);r^=1<<nb[bit];for(int i=0;i<15;i++)t[0][i]^=t[1+bit][i];}
     Basis B=H;for(int i=0;i<15;i++)B.add(t[0][i]);cnt++;
     if(B.has(goal)){surv++;cout<<"PASS "<<nm<<" "<<tag<<" "<<r<<" "<<u<<" "<<v<<endl;}
    }
   }
  }
  cout<<"DONE "<<nm<<" "<<tag<<" "<<cnt<<" "<<surv<<" "<<clock()/1.e6<<endl;
 }
}
```

### strict_d922.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;
struct T {
 L w[4];
 T operator&(const T& o)const {return {w[0]&o.w[0],w[1]&o.w[1],w[2]&o.w[2],w[3]&o.w[3]};}
};
L r[233],goal[8];
T vars[1024],fifth;
L tab8[30][256];
int piv[5],fl[40],fi[40],code[5],other[5];
T row[5],p0[5][5];
L total=0,passed=0,fine=0,hm[58];
inline int odd(T x){return __builtin_parityll((x.w[0]&fifth.w[0])^(x.w[1]&fifth.w[1])^(x.w[2]&fifth.w[2])^(x.w[3]&fifth.w[3]));}
inline L values(T x){
 L v=0;
 for(int k=0;k<4;k++){L w=x.w[k];while(w){v^=r[(k<<6)+__builtin_ctzll(w)];w&=w-1;}}
 return v;
}
struct Basis{
 L h[64],mask=0;
 inline void add(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else {mask|=1ULL<<t;h[t]=x;return;}}
 }
 inline bool has(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else return false;}
  return true;
 }
};



using K=__uint128_t;
K h[233];
K decode(string s){K z=0;for(auto c:s.substr(2))z=(z<<4)+(c<'a'?c-'0':10+c-'a');return z;}
K value5(T x){
 K v=0;for(int k=0;k<4;k++)for(L w=x.w[k];w;w&=w-1)v^=h[(k<<6)+__builtin_ctzll(w)];return v;
}
L hash1(K x){L y=x;for(int i=0;i<16;i++)if((x>>(64+i))&1)y^=(0x6789652846afd436ULL>>i)^(0x548342a567be1c67ULL*(i+1));return y;}
int main(){
 int nm,n,z,nt;
 string s,t;
 while(cin>>s)if(s=="table"){
  cin>>nm>>n>>z>>nt>>s;assert(n==233);L g=hash1(decode(s));
  memset(vars,0,sizeof(vars));
  for(int j=0;j<233;j++){
   int k;cin>>k>>s>>t;r[j]=hash1(decode(s));h[j]=decode(t);
   for(int i=0;i<1024;i++)if(__builtin_parity(k&i))vars[i].w[j/64]|=1ULL<<(j%64);
  }
  L n1=0,n2=0,n3=0;
  for(int a=0;a<7;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<9;c++)for(int d=c+1;d<10;d++){
   int nb[6],l=0;
   for(int i=0;i<10;i++)if(i!=a&&i!=b&&i!=c&&i!=d)nb[l++]=i;
   auto rows=[&](int p){vector<int>s={1<<p};for(int j:nb)if(j>p){int n=s.size();for(int i=0;i<n;i++)s.push_back(s[i]^(1<<j));}return s;};
   for(int u:rows(b))for(int v:rows(c))for(int w:rows(d)){
    T J=vars[u]&vars[v]&vars[w];
    K W=value5(J&vars[1<<a]),DX[6];
    for(int j=a;j<6;j++)DX[j]=value5(J&vars[1<<nb[j]]);
    int x=1<<a;
    for(int k=0;k<(1<<(6-a));k++){
     if(k){int j=a+__builtin_ctz(k);x^=1<<nb[j];W^=DX[j];}
     n1++;
     if(W)continue;
     n2++;
     Basis B;
     for(T M:{J,vars[u]&vars[v]&vars[x],vars[u]&vars[w]&vars[x],vars[v]&vars[w]&vars[x]})
      for(int i=0;i<10;i++)B.add(values(M&vars[1<<i]));
     if(B.has(g)){
      n3++;cout<<"HIT "<<nm<<" "<<x<<" "<<u<<" "<<v<<" "<<w<<" 1024 "<<__builtin_popcountll(B.mask)<<"\n";
     }
    }
   }
  }
  cout<<"DONE "<<nm<<" "<<n1<<" "<<n2<<" "<<n3<<" "<<clock()/1e6<<endl;
 }
}
```

