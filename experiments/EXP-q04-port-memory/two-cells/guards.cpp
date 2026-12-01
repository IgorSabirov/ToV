#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include "scatter.hpp"
using U=unsigned __int128;
U bit(int i){return U(1)<<i;}
const U mask96=(U(1)<<96)-1;
U left(U w){return ((w<<1)&mask96)|(w>>95);}
U right(U w){return (w>>1)|((w&1)<<95);}
struct S { U a=0,b=0,c=0,d=0; };
void add(S& s,int i,int w){
    if(w&1)s.a|=bit(i);
    if(w&2)s.b|=bit(i);
    if(w&4)s.c|=bit(i);
    if(w&8)s.d|=bit(i);
}
int run(S s,int mode,int g,int limit){
    U p=(mode&1)?bit(32):0, q=(mode&2)?bit(32+g):0;
    bool pleft=true,qleft=true;
    s.a|=p|q;
    for(int t=0;t<=limit;t++){
        bool expectA=(mode&1)?t>=1:((mode&2)&&t>=g+1);
        bool expectB=mode==3&&t>=g+4;
        U marks=s.b&~s.d;
        if(bool(s.b&bit(32))!=expectA || bool(s.b&bit(29))!=expectB)return t;
        if(expectA && (!(marks&bit(32)) || ((mode&1)?(p!=bit(32)||pleft):(q!=bit(32)||qleft))))return t;
        if(expectB && (!(marks&bit(29)) || q!=bit(29)||qleft))return t;
        U a0=s.a,k=s.a&s.b;
        scatter(left(k),s.a,s.b,s.c,s.d);
        scatter(right(k),s.b,s.a,s.d,s.c);
        U flip=a0^s.a;
        if(p&flip)pleft=!pleft;
        if(q&flip)qleft=!qleft;
        if(pleft)p=right(p);
        if(qleft)q=right(q);
        s.a=right(s.a);s.c=right(s.c);
    }
    return limit+1;
}
int main(){
    S base;
    const std::array<int,9> word={2,2,8,8,3,8,2,2,2};
    for(int j=0;j<9;j++)add(base,27+j,word[j]);
    std::ofstream out("guards.tsv");out<<"start\twords\tblank\tfirst\tsecond\tboth\n";
    int best=0;
    for(int start:{7,14,19,41,53}){
        for(int k=0;k<4096;k++){
            S s=base; std::string words;
            for(int j=0;j<6;j++){
                int w=((k>>(2*j))&3)*2;
                if(w>=4)w+=4;
                add(s,start+j,w);
                words+="0123456789abcdef"[w];
            }
            std::array<int,4> r{};
            for(int m=0;m<4;m++)r[m]=run(s,m,3,1500);
            best=std::max(best,*std::min_element(r.begin(),r.end()));
            out<<start<<'\t'<<words;
            for(int n:r)out<<'\t'<<n;
            out<<'\n';
        }
    }
    std::cout<<"best min first loss or censor "<<best<<"\n";
}

