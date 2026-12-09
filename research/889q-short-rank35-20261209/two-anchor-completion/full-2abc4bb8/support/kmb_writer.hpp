// SPDX-License-Identifier: Apache-2.0
template<class T> void scalar(ofstream& f,T value){f.write(reinterpret_cast<const char*>(&value),sizeof(T));}
template<class T> void packet(ofstream& f,U kind,const vector<T>& v) {
    scalar(f,L(kind));scalar(f,L(v.size()*sizeof(T)));f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));
}
void write_kmb(const Tape& ops,const char* path) {
    ofstream f(path,ios::binary);assert(f);
    const uint8_t magic[]={0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
    f.write(reinterpret_cast<const char*>(magic),sizeof(magic));
    vector<uint8_t> codes;array<vector<U>,10> planes;
    for(auto g:ops){
        codes.push_back(g.op);
        switch((g.op&48)>>4){case 3:planes[2].push_back(g.a);planes[3].push_back(g.b);planes[4].push_back(g.t);break;
            case 2:planes[5].push_back(g.a);planes[6].push_back(g.b);break;case 1:planes[7].push_back(g.a);break;}
        if(g.op&128)planes[9].push_back(g.condition);
    }
    for(U v:{2u,889u,49140u,4165u})scalar(f,v);
    for(L count:array<L,9>{ops.size(),planes[2].size(),planes[5].size(),planes[7].size(),0,planes[9].size(),0,0,0})scalar(f,count);
    for(U i=0;i<4165;i++){
        bool quantum=i<70;U index=quantum?i:i-70;string name=(quantum?"S":"E")+to_string(index);
        scalar(f,L(0));scalar(f,L(8+name.size()+12*sizeof(U)));scalar(f,U(name.size()));scalar(f,U(12));
        f.write(name.data(),name.size());for(U j=0;j<12;j++)scalar(f,U((quantum?0x80000000u:0u)+12*index+j));
    }
    packet(f,1,codes);for(U s=2;s<=9;s++)packet(f,s,planes[s]);
    vector<U> empty;packet(f,10,empty);packet(f,11,vector<L>{0});
    assert(f);cout<<"{\"Q\":889,\"classical\":49140,\"instructions\":"<<ops.size()<<",\"paid\":"<<planes[2].size()<<"}\n";
}
