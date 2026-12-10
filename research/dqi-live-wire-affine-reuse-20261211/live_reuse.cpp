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
#include <vector>
#include <utility>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
using namespace std;
using U=uint32_t;using L=uint64_t;
constexpr int N=8;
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
struct PH{size_t operator()(const P&p)const{return mix(sig(p.a))^rotl(mix(sig(p.b)),23);}};
struct G {uint8_t op;U a=0,b=0,c=0,m=0,k=0;};
struct Stats {L ccx=0,ccz=0,single=0,pair=0,constant=0,complement=0,scan=0,epochs=0,oldpaid=0,newpaid=0;};
struct Circuit {
    int fd;size_t size;uint8_t*data;array<L,9> dims{};U Q,B,R;L start;
    array<const uint8_t*,12> ptr{};array<L,12> len{};L tail;
    template<class T>T get(L p){T x;assert(p+sizeof(T)<=size);memcpy(&x,data+p,sizeof(T));return x;}
    Circuit(const char*name){
        fd=open(name,O_RDONLY);assert(fd>=0);struct stat st{};if(fstat(fd,&st)!=0){perror("fstat");exit(2);}size=st.st_size;
        data=(uint8_t*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);assert(data!=MAP_FAILED);
        assert(get<U>(16)==2);Q=get<U>(20);B=get<U>(24);R=get<U>(28);
        for(int j=0;j<9;++j)dims[j]=get<L>(32+8*j);
        assert(dims[6]==0&&dims[7]==0&&dims[8]==0);
        L p=104;for(U j=0;j<R;++j){assert(get<L>(p)==0);p+=16+get<L>(p+8);}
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
        memcpy(head.data()+32,d.data(),72);f.write(head.data(),head.size());
        scalar(1);scalar(op.size());f.write((char*)op.data(),op.size());
        for(int j=2;j<=9;++j){scalar(j);scalar(p[j].size()*4);f.write((char*)p[j].data(),p[j].size()*4);}
        f.write((const char*)c.data+c.tail,c.size-c.tail);f.close();assert(f);
    }
};
struct Opt {
    U Q,B,next=1;L epoch=0;Stats st;vector<E> q;vector<L> qsig;
    vector<U> cls,stamp;unordered_map<P,U,PH> prod; bool stale=false;
    vector<U> fastsig_keys; // classical conditions are fresh opaque variables on writes
    Opt(U n,U b):Q(n),B(b),q(n),qsig(n),cls(2*b),stamp(2*b){prod.reserve(10000);reset();}
    E fresh(){return single(next++);}
    void set(U a,E e){assert(a<Q);q[a]=e;qsig[a]=sig(e);}
    void reset(){++epoch;++st.epochs;next=1;prod.clear();for(U i=0;i<Q;++i)set(i,fresh());}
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
        if(a.n*b.n>N)return atom(a,b);
        E r;
        for(int i=0;i<a.n;++i)for(int j=0;j<b.n;++j)r=add(r,atom(single(a.v[i]),single(b.v[j])));
        return r;
    }
    E cond(U k){
        U b=k&0x7fffffff;assert(b<B);U ix=b+(k>>31)*B;
        if(stamp[ix]!=epoch){stamp[ix]=epoch;cls[ix]=next++;}
        return single(cls[ix]);
    }
    void invalidate(U b){assert(b<B);stamp[b]=stamp[b+B]=0;}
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
        if(op==1){w.emit(g);stale=true;return;}
        if(((g.op>>4)&3)==0){
            // Includes classical push/pop and all classical writes.
            if(g.op==129){w.emit(g);stale=true;return;}
            if(g.op&64)invalidate(g.m);
            w.emit(g);return;
        }
        // Limit symbolic lifetime; opaque entry values are treated as independent.
        if(stale||(pc&65535)==0||next>1800000){reset();stale=false;}
        E co=c?cond(g.k):one();
        auto conditional=[&](E e){return c?mul(e,co):e;};
        bool written=false;
        if(op==49||op==48){
            ++st.oldpaid;
            E p=mul(q[g.a],q[g.b]);Link l=connect(p,op==49?(int)g.c:-1);U tgt=g.c;
            if(op==48&&!l.ok){p=mul(q[g.a],q[g.c]);l=connect(p,-1);tgt=g.b;}
            if(op==48&&!l.ok){p=mul(q[g.b],q[g.c]);l=connect(p,-1);tgt=g.a;}
            if(l.ok){
                use(w,g,l,tgt,op==48);written=true;
                log<<pc<<','<<int(g.op)<<','<<g.a<<','<<g.b<<','<<g.c<<','<<g.k<<','<<tgt<<','<<l.a<<','<<l.b<<','<<l.flip<<'\n';
            }
            if(op==49)set(g.c,add(q[g.c],conditional(p)));
        }else if(op==33)set(g.b,add(q[g.b],conditional(q[g.a])));
        else if(op==17)set(g.a,add(q[g.a],co));
        else if(op==34){
            if(!c){E old=q[g.a];set(g.a,q[g.b]);set(g.b,old);}
            else{E d=conditional(add(q[g.a],q[g.b]));E a=add(q[g.a],d),b=add(q[g.b],d);set(g.a,a);set(g.b,b);}
        }else if(op==50){
            ++st.oldpaid;E d=conditional(mul(q[g.a],add(q[g.b],q[g.c])));
            E a=add(q[g.b],d),b=add(q[g.c],d);set(g.b,a);set(g.c,b);
        }else if(op==18||op==80){
            set(g.a,c?add(q[g.a],conditional(q[g.a])):E{});
            if(op==80)invalidate(g.m);
        }else if(op!=16&&op!=19&&op!=32&&op!=23){ // unknown quantum op: forget state
            reset();
        }
        if(!written)w.emit(g);
    }
};
int main(int argc,char**argv){
    assert(argc==4);cerr<<"read header\n";Circuit c(argv[1]);cerr<<"Q="<<c.Q<<" B="<<c.B<<" ops="<<c.dims[0]<<"\n";Opt opt(c.Q,c.B);cerr<<"reserve output\n";Writer out(c,opt.st);cerr<<"begin scan\n";
    ofstream log(argv[3]);log<<"pc,opcode,a,b,c,condition,target,source1,source2,complement\n";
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
    out.save(c,argv[2]);auto s=opt.st;
    cout<<"{\"qubits\":"<<c.Q<<",\"old_ops\":"<<c.dims[0]<<",\"new_ops\":"<<out.op.size()<<",\"old_paid\":"<<s.oldpaid<<",\"new_paid\":"<<s.newpaid<<",\"ccx_reused\":"<<s.ccx<<",\"ccz_reused\":"<<s.ccz<<",\"single_wire\":"<<s.single<<",\"two_wire\":"<<s.pair<<",\"constant\":"<<s.constant<<",\"complement\":"<<s.complement<<",\"epochs\":"<<s.epochs<<"}\n";
}
