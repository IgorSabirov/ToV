// Finite search over fixed-ring QD. Scalar replay is provided separately.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
using U=uint64_t;
U bit(int i){return U(1)<<i;}
struct State { U a=0,b=0,c=0,d=0; };
#include "scatter.hpp"
struct Mark {U p=0; bool left=true; void step(U flip){
    if(flip&p) left=!left;
    if(left) p=std::rotr(p,1);
}};
struct Trial {
    State s;
    Mark first,second;
    void step(){
        U olda=s.a,clump=s.a&s.b;
        scatter(std::rotl(clump,1),s.a,s.b,s.c,s.d);
        scatter(std::rotr(clump,1),s.b,s.a,s.d,s.c);
        first.step(olda^s.a);second.step(olda^s.a);
        s.a=std::rotr(s.a,1);s.c=std::rotr(s.c,1);
    }
};
struct Observation { U a=~U(0),b=~U(0),clean=~U(0); };
Observation observe(State s,int gap,int mode,int start){
    Trial x{s,{mode&1?bit(start):0,true},{mode&2?bit(start+gap):0,true}};
    x.s.a |= x.first.p|x.second.p;
    Observation result;
    for(int t=1;t<=gap+22;t++){
        x.step();
        if(t>=gap+12){
            U stored=x.s.b&~x.s.d;
            result.a &= x.first.left?0:(x.first.p&stored);
            result.b &= x.second.left?0:(x.second.p&stored);
            result.clean &= ~x.s.b;
        }
    }
    return result;
}
int main(){
    std::ofstream out("candidates.tsv"),stats("search.tsv");
    out<<"family\tstate\tgap\tA\tB\tsymmetric\treadyB\n";
    stats<<"family\tlayouts\tstable_double\tcontrols\tsymmetric\tready_both\tstrong\n";
    const int gap=3, start=32;
    for(int family=0;family<5;family++){
        int n=family<2?8:7;
        unsigned nb=1u<<(2*n);
        long layouts=0,first_filter=0,controls=0,sym_total=0,ready_total=0,strong=0;
        int saved[4]={};
        for(unsigned code=0;code<nb;code++){
            std::array<int,64> w{};
            const std::array<int,8> hot={26,27,28,29,30,33,34,35};
            const std::array<int,8> cold={24,25,26,27,28,29,30,31};
            const std::array<int,8> warm={26,27,28,29,30,33,34,35};
            bool precontact=family!=1;
            if(precontact){w[31]=3;w[32]=8;}
            for(int j=0;j<n;j++){
                int index=family==0?hot[j]:(family==1?cold[j]:warm[j]);
                w[index]=((code>>(2*j))&3)*2;
                if(w[index]>=4) w[index]+=4;
            }
            // Additional travelling A1 or A2 is initial hardware, not an input label.
            if(family==2)w[30]|=1;
            if(family==3)w[33]|=4;
            if(family==4)w[33]|=1;
            State initial;
            std::string words;
            for(int j=0;j<64;j++){
                if(w[j]&1)initial.a|=bit(j);
                if(w[j]&2)initial.b|=bit(j);
                if(w[j]&4)initial.c|=bit(j);
                if(w[j]&8)initial.d|=bit(j);
                if(j>=24&&j<=35)words+="0123456789abcdef"[w[j]];
            }
            if((initial.a&(bit(start)|bit(start+gap)))!=0) continue;
            ++layouts;
            auto pair=observe(initial,gap,3,start);
            if(!(pair.a & ~initial.b) || !(pair.b & ~initial.b) || pair.a==pair.b)continue;
            ++first_filter;
            auto once=observe(initial,gap,1,start), none=observe(initial,gap,0,start);
            U a=pair.a,b=pair.b;
            if(once.a!=a||!(once.clean&b)||!(none.clean&a)||!(none.clean&b))continue;
            ++controls;
            auto second=observe(initial,gap,2,start);
            bool sym=(second.b==a)&&(second.clean&b);
            bool ready=(initial.d&a)&&(initial.d&b);
            sym_total+=sym;ready_total+=ready;strong+=sym&&ready;
            int group=2*int(sym)+int(ready);
            if(saved[group]++<500)
                out<<family<<'\t'<<words<<'\t'<<gap<<'\t'<<std::countr_zero(a)<<'\t'
                   <<std::countr_zero(b)<<'\t'<<sym<<'\t'<<ready<<'\n';
        }
        stats<<family<<'\t'<<layouts<<'\t'<<first_filter<<'\t'<<controls<<'\t'<<sym_total
             <<'\t'<<ready_total<<'\t'<<strong<<'\n';
    }
}
