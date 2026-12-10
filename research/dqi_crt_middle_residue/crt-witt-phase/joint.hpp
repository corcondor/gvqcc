#include <set>
// SPDX-License-Identifier: Apache-2.0
// Reconstructed from the actual Vercel compiler commands, mode-3-window path only.
// Upstream Syed Asad Ali lineage. Rebuild SHA must be checked before adoption.
namespace {
constexpr U joint_coin=bit_count, joint_tmp=joint_coin+36, joint_bits=joint_tmp+1;
const Words joint_bank{bank_a,bank_b,bank_c};
struct Term { vector<int> a,b; int slots; };
struct Linear {int k,slot;};
struct Group {int k,l,m,s,d;};
struct Batch {vector<int> outputs;vector<Term> terms;vector<Linear> linear;vector<Group> groups;};
using P=pair<int,int>;
int wide_block=3;
bool crt_enabled=true, joint_karatsuba=true, joint_assemble_enabled=true;
Vec parity_form(const Words& w,const vector<int>& ids,int mask){
 Vec v;for(int i:ids)for(int b=0;b<12;b++)if((mask>>b)&1)v.push_back(w[i][b]);
 sort(v.begin(),v.end());Vec z;for(int q:v){if(!z.empty()&&z.back()==q)z.pop_back();else z.push_back(q);}return z;
}
void emit_form_mapped(Vec a,Vec b,const Words& targets,const Vec& masks,bool repay){
 if(a.empty()||b.empty())return;Vec dst;
 for(int j=0;j<int(targets.size());j++)for(int k=0;k<12;k++)if((masks[j]>>k)&1)dst.push_back(targets[j][k]);
 if(dst.empty())return;
 if(repay){clear_bit(joint_tmp);for(int j=0;j<int(targets.size());j++)for(int k=0;k<12;k++)if((masks[j]>>k)&1)xor_bit(joint_tmp,joint_coin+12*j+k);}
 if(a==b){
  if(repay){auto st=tape.size();for(size_t i=1;i<a.size();i++)cx(a[i],a[0]);auto end=tape.size();z_if(a[0],joint_tmp);undo(st,end);}
  else for(int q:a)for(int t:dst)cx(q,t);
  return;
 }
 auto pivot=[&](){return find_if(a.begin(),a.end(),[&](int q){return !binary_search(b.begin(),b.end(),q);});};
 auto it=pivot();if(it==a.end()){swap(a,b);it=pivot();}assert(it!=a.end());
 int xq=*it,yq=b.front();assert(xq!=yq);auto st=tape.size();
 for(int q:a)if(q!=xq)cx(q,xq);for(int q:b)if(q!=yq)cx(q,yq);
 auto end=tape.size();if(repay)conditioned_cz(xq,yq,joint_tmp);else multiout({xq,yq},dst);undo(st,end);
}
void emit_products(const Words& w,const vector<Term>& terms,const Words& targets,const Vec& power,bool repay){
 for(const auto& t:terms)for(const auto& p:product_terms){Vec masks(targets.size());for(int j=0;j<int(targets.size());j++)if((t.slots>>j)&1)masks[j]=p[2];
 emit_form_mapped(parity_form(w,t.a,project(p[0],power)),parity_form(w,t.b,p[1]),targets,masks,repay);}
}
Vec eval_form(const Words& w,int start,int step,int n,int t,int mask,const Vec& power){
 Vec v;for(int i=0;i<n;i++){int c=pw(t,i);for(int b=0;b<12;b++)if(popcount(unsigned(mask&mul(c,power[b])))&1)v.push_back(w[start+step*i][b]);}
 sort(v.begin(),v.end());Vec z;for(int q:v){if(!z.empty()&&z.back()==q)z.pop_back();else z.push_back(q);}return z;
}
void eval_into(const Words& w,const Vec& ids,int pivot,int t,const Vec& power){
 int q=ids[pivot],cp=pw(t,pivot);Vec map(4096);for(int i=0;i<12;i++)map[1<<i]=mul(cp,power[i]);
 linear_transform(w[q],map);for(int i=0;i<int(ids.size());i++)if(i!=pivot){int c=pw(t,i);Vec cols(12);for(int j=0;j<12;j++)cols[j]=mul(c,power[j]);add_linear(w[ids[i]],w[q],cols);}
}
void emit_group(const Words& w,const Group& g,const Words& targets,const Vec& power,bool repay){
 int n=g.m+g.s-1;assert(4095%n==0&&int(targets.size())==g.s);auto id=basis_image(1);
 Vec aa,bb;for(int i=0;i<g.m;i++)aa.push_back(g.k+i);for(int i=0;i<n;i++)bb.push_back(g.l+i*g.d);
 int ap=-1,bp=-1;
 for(int i=0;i<int(aa.size());i++)if(!binary_search(bb.begin(),bb.end(),aa[i])){ap=i;break;}
 for(int i=0;i<int(bb.size());i++)if(!binary_search(aa.begin(),aa.end(),bb[i])){bp=i;break;}
 for(int e=0;e<n;e++){int t=pw(2,(4095/n)*e);auto st=tape.size();if(ap>=0&&bp>=0){eval_into(w,aa,ap,t,power);eval_into(w,bb,bp,t,id);}auto end=tape.size();
  for(const auto& p:product_terms){Vec masks(g.s);for(int j=0;j<g.s;j++)masks[j]=mul(p[2],pw(t,(n-(g.m-1+j))%n));
   Vec a,b;if(ap>=0&&bp>=0){a=parity_form(w,{aa[ap]},p[0]);b=parity_form(w,{bb[bp]},p[1]);}
   else{a=eval_form(w,g.k,1,g.m,t,p[0],power);b=eval_form(w,g.l,g.d,n,t,p[1],id);}
   emit_form_mapped(a,b,targets,masks,repay);
  }undo(st,end);
 }
}
void emit_linear(const Words& w,const vector<Linear>& terms,const Words& targets,const Vec& power,bool repay){
 for(auto t:terms)for(int b=0;b<12;b++){if(repay){clear_bit(joint_tmp);for(int k=0;k<12;k++)if((power[b]>>k)&1)xor_bit(joint_tmp,joint_coin+12*t.slot+k);z_if(w[t.k][b],joint_tmp);}
 else for(int k=0;k<12;k++)if((power[b]>>k)&1)cx(w[t.k][b],targets[t.slot][k]);}
}
void emit_batch(Plane& plane,const Row& row,const Batch& q,int stride){
 if(q.terms.empty()&&q.linear.empty()&&q.groups.empty())return;
 const auto& w=row.moment_order;int r=row.size();auto power=basis_image(stride);
 Words targets(joint_bank.begin(),joint_bank.begin()+q.outputs.size());
 emit_products(w,q.terms,targets,power,false);emit_linear(w,q.linear,targets,power,false);for(const auto& g:q.groups)emit_group(w,g,targets,power,false);
 for(int i=0;i<int(q.outputs.size());i++){int j=q.outputs[i],last=min(r,2*r-j),check=last==r?was_active:within;
 if(check==within)toggle_interval(1,last,within,row.borrow);copy_selected(targets[i],w[j],check);if(check==within)toggle_interval(1,last,within,row.borrow);}
 for(int i=0;i<int(targets.size());i++)for(int b=0;b<12;b++)hmr(targets[i][b],joint_coin+12*i+b);
 emit_products(w,q.terms,targets,power,true);emit_linear(w,q.linear,targets,power,true);for(const auto& g:q.groups)emit_group(w,g,targets,power,true);plane.write_tape();
}
vector<Batch> plan_stride(int r,int d){
 vector<Batch>batches;
 for(int hi=2*r-1;hi>=d;){int lo=max(d,hi-3*d+1);
  for(int j=hi;j>=lo;j--){Batch t{{j},{},{},{}};
   for(int k=1;k<=j/d;k++){int l=j-d*k;if(k<lo&&l<lo)continue;if(l)t.terms.push_back({{k},{l},1});else t.linear.push_back({k,0});}
   if(!t.terms.empty()||!t.linear.empty())batches.push_back(std::move(t));}
  for(int res=0;res<d;res++){Batch t;for(int j=lo;j<=hi;j++)if(j%d==res)t.outputs.push_back(j);if(t.outputs.empty())continue;set<P> pairs;
   for(int n=0;n<int(t.outputs.size());n++){int j=t.outputs[n];for(int k=1;k<=j/d;k++){int l=j-d*k;if(k>=lo||l>=lo)continue;if(l)pairs.insert({k,l});else t.linear.push_back({k,n});}}
   auto slot=[&](int j){auto it=find(t.outputs.begin(),t.outputs.end(),j);assert(it!=t.outputs.end());return 1<<int(it-t.outputs.begin());};
   if(crt_enabled&&t.outputs.size()>=2){int s=t.outputs.size(),j0=t.outputs[0];
    for(int k=1;k<=j0/d;k++){for(int n:{35,21,15,13,9,7,5,3}){int m=n-s+1;if(m<2||n>=m*s)continue;bool ok=true;
     for(int i=0;i<m&&ok;i++)for(int j=0;j<s;j++)if(!pairs.contains({k+i,t.outputs[j]-d*(k+i)})){ok=false;break;}
     if(!ok)continue;int l=j0-d*(k+m-1);assert(l>0&&l+d*(n-1)<lo);t.groups.push_back({k,l,m,s,d});
     for(int i=0;i<m;i++)for(int j=0;j<s;j++)pairs.erase({k+i,t.outputs[j]-d*(k+i)});k+=m-1;break;}}}
   while(!pairs.empty()){auto [k,l]=*pairs.begin();int j=d*k+l;
    if(joint_karatsuba&&pairs.contains({k+1,l})&&pairs.contains({k,l+d})&&pairs.contains({k+1,l+d})){
     int p=slot(j),m=slot(j+d),z=slot(j+2*d);t.terms.push_back({{k},{l},p|m});t.terms.push_back({{k+1},{l+d},m|z});t.terms.push_back({{k,k+1},{l,l+d},m});
     for(P a:vector<P>{{k,l},{k+1,l},{k,l+d},{k+1,l+d}})pairs.erase(a);}
    else{t.terms.push_back({{k},{l},slot(j)});pairs.erase({k,l});}}
   if(!t.terms.empty()||!t.linear.empty()||!t.groups.empty())batches.push_back(std::move(t));}
  hi=lo-1;
 }return batches;
}
void joint_inverse_series(Plane& plane,const Row& row,bool inverse){
 vector<int> strides{2,4,16};if(inverse)reverse(strides.begin(),strides.end());for(int d:strides){auto p=plan_stride(row.size(),d);if(inverse)reverse(p.begin(),p.end());for(auto& q:p)emit_batch(plane,row,q,d);}
}
void joint_assemble_core(const Row& row){
 int r=row.size();auto power=basis_image(1);
 auto single=[&](int h,int first,int last){if(first>last)return;toggle_interval(h,r,within,row.borrow);copy_selected(row.even[h-1],bank_a,within);for(int j=first;j<=last;j++)add_product(bank_a,row.odd[j-h-1],row.even[j-1]);copy_selected(row.even[h-1],bank_a,within);toggle_interval(h,r,within,row.borrow);};
 for(int h=r-1;h>=1;){if(h==1||!joint_assemble_enabled){single(h,h+1,r);h--;continue;}int low=h-1,n=r-h;
 toggle_interval(low,r,selected,row.borrow);toggle_interval(h,r,within,row.borrow);copy_selected(row.even[low-1],bank_a,selected);copy_selected(row.even[h-1],bank_b,within);
 Words src{bank_a,bank_b};src.insert(src.end(),row.odd.begin(),row.odd.end());add_product(bank_b,row.odd[0],row.even[h]);int l=1;
 for(;l+1<n;l+=2){Words dst{row.even[h+l-1],row.even[h+l],row.even[h+l+1]};vector<Term> t{{{0},{l+2},3},{{1},{l+3},6},{{0,1},{l+2,l+3},2}};emit_products(src,t,dst,power,false);}
 for(;l<n;l++){add_product(bank_a,row.odd[l],row.even[h+l-1]);add_product(bank_b,row.odd[l],row.even[h+l]);}
 add_product(bank_a,row.odd[n],row.even[r-1]);copy_selected(row.even[h-1],bank_b,within);add_product(bank_a,row.odd[0],row.even[h-1]);copy_selected(row.even[low-1],bank_a,selected);toggle_interval(h,r,within,row.borrow);toggle_interval(low,r,selected,row.borrow);h-=2;
 }
}
template<class Phase>void joint_walk(Plane& plane,Phase phase){
 shuffle(plane);
 for(int i=0;i<35;i++){Row row(i);contract_pre(row);plane.write_tape();joint_inverse_series(plane,row,false);contract_post(row);plane.write_tape();}
 for(int i=34;i>=0;i--){assemble(Row(i));plane.write_tape();}
 phase(plane,Row(0));
 for(int i=0;i<35;i++){assemble(Row(i));plane.write_tape(true);}
 for(int i=34;i>=0;i--){Row row(i);contract_post(row);plane.write_tape(true);joint_inverse_series(plane,row,true);contract_pre(row);plane.write_tape(true);}
 Vec order(70);Words wires;for(int i=0;i<35;i++)order[2*i]=i,order[2*i+1]=35+i;for(int i=0;i<70;i++)wires.push_back(word(i));
 permute(wires,order);for(auto& g:tape)g={34,g.b,g.t};plane.gate({17,selected});plane.write_tape(true);plane.gate({17,selected});
}
}
