// SPDX-License-Identifier: Apache-2.0
// Exact live-wire reuse. No probabilistic fingerprints in acceptance decisions.
// Unknown expressions are forgotten conservatively at guards and window boundaries.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <map>
#include <vector>
#include <utility>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
using namespace std;
using U=uint32_t;using L=uint64_t;
constexpr int N=48;
struct E {
    array<U,N> v{}; uint8_t n=0;
    bool operator==(const E&o)const{return n==o.n&&equal(v.begin(),v.begin()+n,o.v.begin());}
    bool operator<(const E&o)const{return lexicographical_compare(v.begin(),v.begin()+n,o.v.begin(),o.v.begin()+o.n);}
};
E single(U k){E x;x.n=1;x.v[0]=k;return x;}
E one(){return single(0);}
L mix(L x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
L sig(const E&x){L r=0;for(int i=0;i<x.n;++i)r^=mix(x.v[i]);return r;}
struct P{E a,b;bool operator==(const P&o)const{return a==o.a&&b==o.b;}};
struct EH{size_t operator()(const E&e)const{return sig(e);}};
struct PH{size_t operator()(const P&p)const{return mix(sig(p.a))^rotl(mix(sig(p.b)),23);}};
struct G {uint8_t op;U a=0,b=0,c=0,m=0,k=0;};
struct Stats {L ccx=0,ccz=0,single=0,pair=0,constant=0,complement=0,scan=0,epochs=0,transport=0,cached=0,oldpaid=0,newpaid=0;};
struct Circuit {
    int fd;size_t size;uint8_t*data;array<L,9> dims{};U Q,B,R;L start;vector<bool> inputs;
    array<const uint8_t*,12> ptr{};array<L,12> len{};L tail;
    template<class T>T get(L p){T x;assert(p+sizeof(T)<=size);memcpy(&x,data+p,sizeof(T));return x;}
    Circuit(const char*name){
        fd=open(name,O_RDONLY);assert(fd>=0);struct stat st{};if(fstat(fd,&st)!=0){perror("fstat");exit(2);}size=st.st_size;
        data=(uint8_t*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);assert(data!=MAP_FAILED);
        assert(get<U>(16)==2);Q=get<U>(20);B=get<U>(24);R=get<U>(28);
        for(int j=0;j<9;++j)dims[j]=get<L>(32+8*j);
        assert(dims[6]==0&&dims[7]==0&&dims[8]==0);
        L p=104;inputs.resize(Q);for(U j=0;j<R;++j){assert(get<L>(p)==0);L n=get<L>(p+8);U sz=get<U>(p+16),words=get<U>(p+20);
          assert(n==8+sz+4*words);for(U k=0;k<words;++k){U w=get<U>(p+24+sz+4*k);if(w>>31){assert((w&0x7fffffff)<Q);inputs[w&0x7fffffff]=true;}}
          p+=16+n;}assert(count(inputs.begin(),inputs.end(),true)==840);
        start=p;
        for(int j=1;j<=9;++j){assert(get<L>(p)==(L)j);len[j]=get<L>(p+8);ptr[j]=data+p+16;p+=16+len[j];assert(p<=size);}
        tail=p;assert(get<L>(p)==10&&get<L>(p+8)==0);
        assert(get<L>(p+16)==11&&get<L>(p+24)==8&&get<L>(p+32)==0&&p+40==size);
        assert(len[1]==dims[0]);
        for(int j=2;j<=4;++j)assert(len[j]==dims[1]*4);
        for(int j=5;j<=6;++j)assert(len[j]==dims[2]*4);
        assert(len[7]==dims[3]*4&&len[8]==dims[4]*4&&len[9]==dims[5]*4);
    }
    ~Circuit(){munmap(data,size);close(fd);}
    U word(int col,L i)const{U x;memcpy(&x,ptr[col]+4*i,4);return x;}
};
struct Writer {
    vector<uint8_t> op;array<vector<U>,10> p;
    Stats&st;
    Writer(const Circuit&c,Stats&s):st(s){op.reserve(c.dims[0]+c.dims[1]);for(int j=2;j<=9;++j)p[j].reserve(c.len[j]/4+(j==5||j==6?c.dims[1]*2:0));}
    void emit(G g){op.push_back(g.op);
        switch((g.op>>4)&3){
          case 3:p[2].push_back(g.a);p[3].push_back(g.b);p[4].push_back(g.c);++st.newpaid;break;
          case 2:p[5].push_back(g.a);p[6].push_back(g.b);break;
          case 1:p[7].push_back(g.a);break;
        }
        if(g.op&64)p[8].push_back(g.m);
        if(g.op&128)p[9].push_back(g.k);
    }
    void save(const Circuit&c,const char*name){
        ofstream f(name,ios::binary);assert(f);
        auto scalar=[&](L x){f.write((char*)&x,8);};
        vector<char> head(c.data,c.data+c.start);
        array<L,9>d={op.size(),p[2].size(),p[5].size(),p[7].size(),p[8].size(),p[9].size(),0,0,0};
        U bits=c.B+1;memcpy(head.data()+24,&bits,4);memcpy(head.data()+32,d.data(),72);f.write(head.data(),head.size());
        scalar(1);scalar(op.size());f.write((char*)op.data(),op.size());
        for(int j=2;j<=9;++j){scalar(j);scalar(p[j].size()*4);f.write((char*)p[j].data(),p[j].size()*4);}
        f.write((const char*)c.data+c.tail,c.size-c.tail);f.close();assert(f);
    }
};
struct Opt {
    U Q,B,next=1;L epoch=0;Stats st;vector<E> q;vector<L> qsig;
    vector<U> cls,stamp;unordered_map<P,U,PH> prod;
    struct Frame {E guard;L scope;bool broken=false;array<L,16> touched{};vector<pair<U,E>> changes;vector<U> writes;};
    vector<Frame> frames;L scope_seq=0;
    vector<L> qwrite,cwrite,touch,reserved;
    struct Hist {L pc,lo,hi,scope;U target,a,b;bool conditional;U cond;};
    unordered_map<E,vector<Hist>,EH> history;
    map<L,vector<G>> extra;
    vector<bool> input;
    L cur=0;
    vector<U> fastsig_keys; // classical conditions are fresh opaque variables on writes
    Opt(U n,U b,const vector<bool>&in):Q(n),B(b),q(n),qsig(n),cls(2*b),stamp(2*b),qwrite(n),cwrite(b),touch(n),reserved(n),input(in){
        prod.reserve(10000);history.reserve(10000);++epoch;++st.epochs;
        for(U i=0;i<Q;++i)plain(i,input[i]?fresh():E{});
    }
    E fresh(){return single(next++);}
    void plain(U a,E e){assert(a<Q);q[a]=e;qsig[a]=sig(e);}
    void set(U a,E e){
        if(q[a]==e)return;
        if(!frames.empty()&&!frames.back().broken){auto&f=frames.back();L mask=1ULL<<(a%64);
            if(!(f.touched[a/64]&mask)){f.touched[a/64]|=mask;f.changes.emplace_back(a,q[a]);}}
        plain(a,e);
    }
    L scope()const{return frames.empty()?0:frames.back().scope;}
    void reset(bool forget=false){
        ++epoch;++st.epochs;next=1;prod.clear();history.clear();
        for(auto&f:frames){f.broken=true;f.changes.clear();f.writes.clear();}
        unordered_map<E,E,EH> aliases;
        for(U i=0;i<Q;++i){
            E old=q[i];if(forget){plain(i,fresh());continue;}
            if(!old.n||old==one())continue;
            auto[it,newone]=aliases.try_emplace(old,E{});if(newone)it->second=fresh();
            plain(i,it->second);
        }
    }
    E add(const E&a,const E&b){
        E r;int i=0,j=0;
        while(i<a.n||j<b.n){
            if(i<a.n&&j<b.n&&a.v[i]==b.v[j]){++i;++j;continue;}
            if(r.n==N)return fresh(); // sound over-approximation, never reuse a guessed equality
            r.v[r.n++]=(j==b.n||(i<a.n&&a.v[i]<b.v[j]))?a.v[i++]:b.v[j++];
        }return r;
    }
    // Atom for a known pair of exact expressions (full keys, no hash-only acceptance).
    E atom(E a,E b){
        if(!a.n||!b.n)return {};
        if(a==b)return a;
        if(a==one())return b;if(b==one())return a;
        if(b<a)swap(a,b);P k{a,b};
        auto[it,added]=prod.try_emplace(k,next);if(added)++next;
        return single(it->second);
    }
    E mul(const E&a,const E&b){
        if(!a.n||!b.n||a==b||a==one()||b==one())return atom(a,b);
        // Keep general nonlinear products as exact opaque pair atoms, but
        // peel off complements so X and inverse X never lose product identity.
        E x=a,y=b;bool ca=x.v[0]==0,cb=y.v[0]==0;
        if(ca)x=add(x,one());if(cb)y=add(y,one());
        E r;
        if(x.n*y.n<=4){
            for(int i=0;i<x.n;++i)for(int j=0;j<y.n;++j)r=add(r,atom(single(x.v[i]),single(y.v[j])));
        }else r=atom(x,y);
        if(ca)r=add(r,y);if(cb)r=add(r,x);if(ca&&cb)r=add(r,one());
        return r;
    }
    E cond(U k){
        U b=k&0x7fffffff;assert(b<B);U ix=b+(k>>31)*B;
        if(stamp[ix]!=epoch){stamp[ix]=epoch;cls[ix]=next++;}
        return single(cls[ix]);
    }
    void invalidate(U b){
        assert(b<B);stamp[b]=stamp[b+B]=0;
        if(!frames.empty()&&!frames.back().broken)frames.back().writes.push_back(b);
    }
    void push(U k){if(next>65000)reset();Frame f;f.guard=cond(k);f.scope=++scope_seq;frames.push_back(move(f));}
    void pop(){
        assert(!frames.empty());Frame f=move(frames.back());frames.pop_back();
        if(f.broken){reset(true);return;}
        for(auto [a,old]:f.changes){E v=q[a];plain(a,old);set(a,add(old,mul(f.guard,add(old,v))));}
        for(U b:f.writes)invalidate(b);
    }
    void remember(const E&p,const G&g,L lo,L hi,L pc){
        if(!p.n||p==one())return;
        auto&v=history[p];if(v.size()>=8)v.erase(v.begin());
        v.push_back({pc,lo,hi,scope(),g.c,g.a,g.b,bool(g.op&128),g.k});
    }
    bool cache(const E&p,U a,U b,U target,const G&g,L pc,Writer&w,ofstream&log){
        if(!p.n||p==one())return false;
        auto it=history.find(p);if(it==history.end())return false;
        bool phase=(g.op&127)==48,conditional=g.op&128;
        for(auto h=it->second.rbegin();h!=it->second.rend();++h){
            if(h->scope!=scope()||h->conditional||h->pc>=pc||pc-h->pc>1000000)continue;
            int spare=-1;
            for(int i=(int)Q-1;i>=0;--i){
                if((U)i==a||(U)i==b||(U)i==target||(U)i==h->a||(U)i==h->b||(U)i==h->target)continue;
                if(q[i].n||touch[i]>h->pc||reserved[i]>h->pc)continue;
                spare=i;break;
            }
            if(spare<0)continue;
            // Dirty target may have any entry value: the two copies cancel it.
            // Cache is known clean on this active branch and has no other users.
            G copy{33,h->target,(U)spare};
            extra[h->lo].push_back(copy);extra[h->hi].push_back(copy);
            w.emit({uint8_t((phase?32:33)|(conditional?128:0)),(U)spare,target,0,0,g.k});
            // Reset cache without recomputing its product. Current a,b carry the
            // very same Boolean product, so measurement phase is exactly repaid.
            w.emit({80,(U)spare,0,0,B,0});
            w.emit({160,a,b,0,0,B});
            w.emit({64,0,0,0,B,0});
            reserved[spare]=pc+1;++st.cached;
            if(phase)++st.ccz;else ++st.ccx;
            log<<pc<<','<<int(g.op)<<','<<g.a<<','<<g.b<<','<<g.c<<','<<g.k<<','<<target<<','<<spare<<",-3,0,"<<h->pc<<'\n';
            return true;
        }return false;
    }
    bool transport(const E&p,U c,const G&g,L pc,ofstream&log){
        auto it=history.find(p);if(it==history.end())return false;
        bool conditional=g.op&128;
        for(auto h=it->second.rbegin();h!=it->second.rend();++h){
            if(h->scope!=scope()||h->target==c||qwrite[c]>h->pc)continue;
            if(h->conditional&&(!conditional||h->cond!=g.k))continue;
            if(conditional&&cwrite[g.k&0x7fffffff]>h->pc)continue;
            G phase{uint8_t(conditional?160:32),h->target,c,0,0,g.k};
            extra[h->lo].push_back(phase);extra[h->hi].push_back(phase);
            ++st.ccz;++st.transport;
            log<<pc<<','<<int(g.op)<<','<<g.a<<','<<g.b<<','<<g.c<<','<<g.k<<','<<c<<','<<h->target<<",-2,0,"<<h->pc<<'\n';
            return true;
        }return false;
    }
    // Compare exact canonical XOR expressions. A signature only filters candidates.
    // "excluded" is the CCX destination, never used as a replacement control.
    int findwire(const E&e,L h,int excluded,int excluded2=-1){
        for(U j=0;j<Q;++j)if((int)j!=excluded&&(int)j!=excluded2&&qsig[j]==h&&q[j]==e)return j;
        return -1;
    }
    struct Link {int a=-1,b=-1;bool flip=false;bool ok=false;};
    Link connect(const E&p,int excluded){
        ++st.scan;
        if(!p.n)return {-1,-1,false,true};if(p==one())return {-1,-1,true,true};
        L h=sig(p);
        int j=findwire(p,h,excluded);if(j>=0)return {j,-1,false,true};
        E neg=add(p,one());j=findwire(neg,sig(neg),excluded);if(j>=0)return {j,-1,true,true};
        // Try an already materialized dirty product p=x XOR y. Require
        // exact equality, disjoint destination; no recomputation of p.
        for(U a=0;a<Q;++a){
            if((int)a==excluded||!q[a].n)continue;
            bool overlap=false;
            for(int z=0;z<p.n;++z)if(binary_search(q[a].v.begin(),q[a].v.begin()+q[a].n,p.v[z])){overlap=true;break;}
            if(!overlap)continue;
            E y=add(p,q[a]);if(!y.n)continue;
            int b=findwire(y,h^qsig[a],excluded,a);
            if(b>=0)return {(int)a,b,false,true};
        }
        return {};
    }
    void use(Writer&w,const G&g,Link l,U target,bool phase){
        bool c=(g.op&128)!=0;uint8_t two=(phase?32:33)|(c?128:0),uni=(phase?16:17)|(c?128:0);
        if(l.flip)w.emit({uni,target,0,0,0,g.k});
        for(int a:{l.a,l.b})if(a>=0){
            if(phase&&(U)a==target)w.emit({uni,target,0,0,0,g.k});
            else {assert((U)a!=target);w.emit({two,(U)a,target,0,0,g.k});}
        }
        if(l.a<0)++st.constant;else if(l.b>=0)++st.pair;else if(l.flip)++st.complement;else ++st.single;
        if(phase)++st.ccz;else ++st.ccx;
    }
    void step(Writer&w,G g,L pc,ofstream&log){
        uint8_t op=g.op&127;bool c=g.op&128;
        cur=pc+1;
        if(g.op==129){push(g.k);w.emit(g);return;}
        if(g.op==1){pop();w.emit(g);return;}
        if(((g.op>>4)&3)==0){
            if(g.op&64){cwrite[g.m]=pc+1;invalidate(g.m);}
            w.emit(g);return;
        }
        if(next>65000)reset();
        // The original tape's physical touch log excludes all inserted gates;
        // separate reserved[] prevents overlapping cache lifetimes.
        switch((g.op>>4)&3){case 3:touch[g.c]=pc+1;[[fallthrough]];case 2:touch[g.b]=pc+1;[[fallthrough]];case 1:touch[g.a]=pc+1;break;}
        E co=c?cond(g.k):one();
        auto conditional=[&](E e){return c?mul(e,co):e;};
        bool written=false;
        if(op==49||op==48){
            ++st.oldpaid;
            E p=mul(q[g.a],q[g.b]);Link l=connect(p,op==49?(int)g.c:-1);U tgt=g.c;
            if(op==48&&!l.ok&&transport(p,g.c,g,pc,log))written=true;
            if(op==48&&!l.ok&&!written){p=mul(q[g.a],q[g.c]);l=connect(p,-1);tgt=g.b;if(!l.ok&&transport(p,tgt,g,pc,log))written=true;}
            if(op==48&&!l.ok&&!written){p=mul(q[g.b],q[g.c]);l=connect(p,-1);tgt=g.a;if(!l.ok&&transport(p,tgt,g,pc,log))written=true;}
            L before=w.op.size();
            if(!l.ok&&!written){
                if(op==49)written=cache(p,g.a,g.b,g.c,g,pc,w,log);
                else{
                    E x=mul(q[g.a],q[g.b]);written=cache(x,g.a,g.b,g.c,g,pc,w,log);
                    if(!written){x=mul(q[g.a],q[g.c]);written=cache(x,g.a,g.c,g.b,g,pc,w,log);}
                    if(!written){x=mul(q[g.b],q[g.c]);written=cache(x,g.b,g.c,g.a,g,pc,w,log);}
                }
            }
            if(l.ok&&!written){
                use(w,g,l,tgt,op==48);written=true;
                log<<pc<<','<<int(g.op)<<','<<g.a<<','<<g.b<<','<<g.c<<','<<g.k<<','<<tgt<<','<<l.a<<','<<l.b<<','<<l.flip<<",-1\n";
            }
            if(op==49){
                if(!written){w.emit(g);written=true;}
                remember(p,g,before,w.op.size(),pc);
                set(g.c,add(q[g.c],conditional(p)));qwrite[g.c]=pc+1;
            }
        }else if(op==33){set(g.b,add(q[g.b],conditional(q[g.a])));qwrite[g.b]=pc+1;}
        else if(op==17){set(g.a,add(q[g.a],co));qwrite[g.a]=pc+1;}
        else if(op==34){qwrite[g.a]=qwrite[g.b]=pc+1;
            if(!c){E old=q[g.a];set(g.a,q[g.b]);set(g.b,old);}
            else{E d=conditional(add(q[g.a],q[g.b]));E a=add(q[g.a],d),b=add(q[g.b],d);set(g.a,a);set(g.b,b);}
        }else if(op==50){
            ++st.oldpaid;qwrite[g.b]=qwrite[g.c]=pc+1;E d=conditional(mul(q[g.a],add(q[g.b],q[g.c])));
            E a=add(q[g.b],d),b=add(q[g.c],d);set(g.b,a);set(g.c,b);
        }else if(op==18||op==80){
            set(g.a,c?add(q[g.a],conditional(q[g.a])):E{});qwrite[g.a]=pc+1;
            if(op==80){cwrite[g.m]=pc+1;invalidate(g.m);}
        }else if(op!=16&&op!=19&&op!=32&&op!=23){ // unknown quantum op: forget state
            reset(true);
        }
        if(!written)w.emit(g);
    }
};
int main(int argc,char**argv){
    assert(argc==4);cerr<<"read header\n";Circuit c(argv[1]);cerr<<"Q="<<c.Q<<" B="<<c.B<<" ops="<<c.dims[0]<<"\n";Opt opt(c.Q,c.B,c.inputs);cerr<<"reserve output\n";Writer out(c,opt.st);cerr<<"begin scan\n";
    ofstream log(argv[3]);log<<"pc,opcode,a,b,c,condition,target,source1,source2,complement,transport_pc\n";
    L i3=0,i2=0,i1=0,ib=0,ic=0;
    for(L pc=0;pc<c.dims[0];++pc){
        G g{};g.op=c.ptr[1][pc];
        switch((g.op>>4)&3){
          case 3:g.a=c.word(2,i3);g.b=c.word(3,i3);g.c=c.word(4,i3++);break;
          case 2:g.a=c.word(5,i2);g.b=c.word(6,i2++);break;
          case 1:g.a=c.word(7,i1++);break;
        }
        if(g.op&64)g.m=c.word(8,ib++);
        if(g.op&128)g.k=c.word(9,ic++);
        opt.step(out,g,pc,log);
        if(pc%20000000==0)cerr<<"pc="<<pc<<" saved="<<(opt.st.ccx+opt.st.ccz)<<" epochs="<<opt.st.epochs<<'\n';
    }
    assert(i3==c.dims[1]&&i2==c.dims[2]&&i1==c.dims[3]&&ib==c.dims[4]&&ic==c.dims[5]);
    assert(opt.st.oldpaid==c.dims[1]);assert(opt.st.newpaid+opt.st.ccx+opt.st.ccz==opt.st.oldpaid);
    // Insert two diagonal gates around each previously evaluated product.
    // They commute through all basis-preserving operations as a pathwise phase.
    Stats final_stats;Writer finalout(c,final_stats);
    L j3=0,j2=0,j1=0,jb=0,jc=0;auto e=opt.extra.begin();
    for(L k=0;k<=out.op.size();++k){
        if(e!=opt.extra.end()&&e->first==k){for(auto g:e->second)finalout.emit(g);++e;}
        if(k==out.op.size())break;
        G g{};g.op=out.op[k];switch((g.op>>4)&3){
        case 3:g.a=out.p[2][j3];g.b=out.p[3][j3];g.c=out.p[4][j3++];break;
        case 2:g.a=out.p[5][j2];g.b=out.p[6][j2++];break;
        case 1:g.a=out.p[7][j1++];break;}
        if(g.op&64)g.m=out.p[8][jb++];if(g.op&128)g.k=out.p[9][jc++];finalout.emit(g);
    }
    assert(e==opt.extra.end()&&final_stats.newpaid==opt.st.newpaid&&opt.frames.empty());
    finalout.save(c,argv[2]);auto s=opt.st;
    cout<<"{\"qubits\":"<<c.Q<<",\"old_ops\":"<<c.dims[0]<<",\"new_ops\":"<<finalout.op.size()<<",\"old_paid\":"<<s.oldpaid<<",\"new_paid\":"<<s.newpaid<<",\"ccx_reused\":"<<s.ccx<<",\"ccz_reused\":"<<s.ccz<<",\"single_wire\":"<<s.single<<",\"two_wire\":"<<s.pair<<",\"constant\":"<<s.constant<<",\"complement\":"<<s.complement<<",\"temporal_phase_reuse\":"<<s.transport<<",\"cached_products\":"<<s.cached<<",\"epochs\":"<<s.epochs<<"}\n";
}
