#include <cstdint>
#include <iostream>
#include "scatter.hpp"
int main(){
    using U=uint64_t;
    for(int l=0;l<16;l++) for(int v=0;v<16;v++) for(int r=0;r<16;r++){
        U a=v&1,b=(v>>1)&1,c=(v>>2)&1,d=(v>>3)&1;
        scatter(U((l&3)==3),a,b,c,d);
        scatter(U((r&3)==3),b,a,d,c);
        std::cout<<int(a+2*b+4*c+8*d)<<'\n';
    }
}
