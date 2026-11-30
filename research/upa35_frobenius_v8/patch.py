from pathlib import Path
p=Path('build7.cpp').read_text()
p=p.replace('M+25,70+4095','M+37,70+4095').replace('nb=M+25,N=', 'nb=M+37,N=')
# Jointly evaluate possibly overlapping linear forms without a copied field word.
insert=r'''
struct JointEval{EvalPlan a,b;};
optional<JointEval> joint_eval(const vector<int>&A,const P&ac,const vector<int>&B,const P&bc){
 auto a=evplan(A,ac);int p=A[a.pivot]; map<int,int> coeff;for(int j=0;j<(int)B.size();j++)coeff[B[j]]^=bc[j];
 int ratio=mul(coeff[p],inv(ac[a.pivot]));for(int j=0;j<(int)A.size();j++)if(A[j]!=p)coeff[A[j]]^=mul(ratio,ac[j]);coeff[p]=ratio;
 vector<int> w;P c;int q=-1;for(auto [x,v]:coeff)if(v){if(x!=p&&(q<0||linear(v).size()<linear(c[q]).size()))q=w.size();w.push_back(x);c.push_back(v);}
 if(q<0)return nullopt;return JointEval{move(a),EvalPlan{q,move(w),move(c),{}}};
}
vector<JointEval> bulk_plan(const vector<int>&A,const vector<int>&B,int k){
 int n=B.size(),l=A.size();auto &g=lagrange(n);vector<JointEval> result;int root=4096/k;
 for(int j=0;j<n;j++){P ac;for(int i=0;i<l;i++)ac.push_back(fpow(g.powers[j][i],root));auto z=joint_eval(A,ac,B,g.lag[j]);if(!z)return {};result.push_back(move(*z));}return result;
}
void joint_tensor(Full&t,int a,int b,const vector<int>&out,const P&weights,const vector<Term>&tensor,int s,bool phase){
 int pa=s,pb=s+1,z=s+2,ca=0,cb=0;vector<Term> r=tensor;while(!r.empty()){int k=0,bc=100;for(int j=0;j<(int)r.size();j++){int c=__builtin_popcount(r[j].l^ca)+__builtin_popcount(r[j].r^cb);if(c<bc){bc=c;k=j;}}auto v=r[k];r[k]=r.back();r.pop_back();form(t,a,pa,ca^v.l);form(t,b,pb,cb^v.r);ca=v.l;cb=v.r;if(!phase)t.ccx(pa,pb,z);for(int i=0;i<(int)out.size();i++){int val=mul(v.v,weights[i]);for(int j=0;val;j++,val>>=1)if(val&1){if(!phase)t.cx(z,out[i]+j);else t.op(160,pa,pb,0,0,C1+12*i+j);}}if(!phase)t.erase(pa,pb,z);}form(t,a,pa,ca);form(t,b,pb,cb);
}
void bulkpower3(Full&t,const vector<int>&A,const vector<int>&B,const vector<int>&out,int k,bool phase){
 int n=B.size();assert(out.size()==3&&n==A.size()+2);auto plans=bulk_plan(A,B,k);assert(plans.size()==B.size());auto &g=lagrange(n);for(int j=0;j<n;j++){auto &p=plans[j];int a=evalmove(t,p.a),b=evalmove(t,p.b);assert(a!=b);joint_tensor(t,b,a,out,P(g.powers[j].begin(),g.powers[j].begin()+3),powT[k],883,phase);evalmove(t,p.b,true);evalmove(t,p.a,true);}
}
'''
p=p.replace('void bulkcross(',insert+'\nvoid bulkcross(')
start=p.index('void unitrecip(');end=p.index('void extract(',start)
p=p[:start]+r'''// Select two- and three-output rectangles by exact field-product count.
long long rectangles2=0,rectangles3=0;
void unitrecip(Full&t,const vector<int>&w){int n=w.size(),tmp=847,s=859,flag=862;vector<int>ks;if(n>2)ks.push_back(2);if(n>4)ks.push_back(4);if(n>16)ks.push_back(16);for(int k:ks){auto f=cols(k);auto&tt=powT[k];int H=n-1;while(H>=k){int L=max(k,H-15);struct Rect{vector<int> ys;int lo,hi;};vector<Rect>rect;map<int,pair<int,int>>skip;
 for(int residue=0;residue<k;residue++){
  vector<int>ys;for(int i=L;i<=H;i++)if(i%k==residue)ys.push_back(i);int m=ys.size();vector<int>dp(m+1),choice(m,1);vector<Rect>rr(m);
  for(int j=m-1;j>=0;j--){dp[j]=dp[j+1];for(int h=2;h<=3&&j+h<=m;h++){int y1=ys[j],y2=ys[j+h-1],lo=max(1,(y2-L+k)/k),hi=min(L-1,(y1-1)/k),l=hi-lo+1;if(l<3)continue;int gain=h*l-(l+h-1);if(gain+dp[j+h]<=dp[j])continue;vector<int>A,B;for(int i=hi;i>=lo;i--)A.push_back(w[i]);int start=y1-k*hi;for(int i=0;i<l+h-1;i++)B.push_back(w[start+k*i]);if(h==3&&bulk_plan(A,B,k).empty())continue;dp[j]=gain+dp[j+h];choice[j]=h;rr[j]={vector<int>(ys.begin()+j,ys.begin()+j+h),lo,hi};}}
  for(int j=0;j<m;){int h=choice[j];if(h>1){rect.push_back(rr[j]);for(int y:rr[j].ys)skip[y]={rr[j].lo,rr[j].hi};}j+=h;}}
 for(int i=H;i>=L;i--){vector<int>ls;for(int l=1;k*l<=i;l++)if(!skip.count(i)||l<skip[i].first||l>skip[i].second)ls.push_back(l);if(ls.empty())continue;for(int l:ls){int a=i-k*l;if(!a)linxor(t,w[l],tmp,f);else products(t,w[a],w[l],tmp,tt,s);}ltflag(t,n-i,flag);for(int j=0;j<12;j++)t.ccx(flag,tmp+j,w[i]+j);ltflag(t,n-i,flag);t.hword(tmp);for(int l:ls){int a=i-k*l;if(!a)linxor(t,w[l],0,f,true);else products(t,w[a],w[l],0,tt,s,true);}t.clearbits();}
 for(auto r:rect){int l=r.hi-r.lo+1,h=r.ys.size();vector<int>A,B,o;for(int i=0;i<h;i++)o.push_back(847+12*i);for(int i=r.hi;i>=r.lo;i--)A.push_back(w[i]);int start=r.ys[0]-k*r.hi;for(int i=0;i<l+h-1;i++){assert(start+k*i<L&&start+k*i>0);B.push_back(w[start+k*i]);}if(h==2){rectangles2++;bulkpower(t,A,B,o,k,false);}else{rectangles3++;bulkpower3(t,A,B,o,k,false);}for(int i=0;i<h;i++){int y=r.ys[i],flag=886;ltflag(t,n-y,flag);for(int j=0;j<12;j++)t.ccx(flag,o[i]+j,w[y]+j);ltflag(t,n-y,flag);}for(int i=0;i<h;i++)for(int j=0;j<12;j++)t.op(80,o[i]+j,0,0,C1+12*i+j);if(h==2)bulkpower(t,A,B,o,k,true);else bulkpower3(t,A,B,o,k,true);t.clearbits(12*h);}
 H=L-1;}}}
''' + p[end:]
p=p.replace('t.writefull(path);}', 'cerr<<"rectangles2="<<rectangles2<<" rectangles3="<<rectangles3<<"\\n";t.writefull(path);}')
Path('build8.cpp').write_text(p)
r=Path('replay.cpp').read_text().replace('nb==r.B','nb<=r.B').replace('s.b=b;r.reset()','copy(b.begin(),b.end(),s.b.begin());r.reset()').replace('cb|=s.b[i]^b[i]','cb|=s.b[i]^(i<nb?b[i]:V{})')
Path('replay8.cpp').write_text(r)
