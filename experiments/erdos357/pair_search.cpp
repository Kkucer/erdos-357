#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
using U=uint64_t;
U need(U w){
    int y[43],n=0;
    for(;w;w&=w-1)y[n++]=__builtin_ctzll(w);
    for(int i=0;i<3;i++)y[40+i]=y[i]+64;
    U f=0;
    for(int i=0;i<40;i++)f|=U(1)<<((256-y[i]-y[i+1]-y[i+2]-y[i+3])&63);
    return f;
}
int main(int argc,char**){
    std::mt19937 g(357);
    for(int mode=argc>1?2:0;mode<(argc>1?4:2);mode++){
        int best=100,found=0;
        for(int rep=0;rep<2000 && found<10;rep++){
            U w[2]={0x1f1f1f1f1f1f1f1fULL,0xf8f8f8f8f8f8f8f8ULL},f[2]={need(w[0]),need(w[1])};
            auto score=[&](){
                int penalty=3*(!(f[0]&w[0])+!(f[1]&w[1]));
                if(mode<2)return __builtin_popcountll(f[0]&w[1])+__builtin_popcountll(f[1]&w[0])+penalty;
                int y[83],n=0;
                for(int k=0;k<2;k++)for(U x=w[k];x;x&=x-1)y[n++]=64*k+__builtin_ctzll(x);
                for(int i=0;i<3;i++)y[80+i]=128+y[i];
                for(int i=0;i<80;i++){
                    int t=(512-y[i]-y[i+1]-y[i+2]-y[i+3])&127;
                    penalty+=(w[t/64]>>(t%64))&1;
                }
                return penalty;
            };
            int s=score();
            for(int t=0;t<30000 && s;t++){
                int k=g()%2,i=g()%64,j=mode%2?g()%64:i/8*8+g()%8;
                if(!(((w[k]>>i)^(w[k]>>j))&1))continue;
                U flip=(U(1)<<i)|(U(1)<<j),old=f[k];
                w[k]^=flip;f[k]=need(w[k]);int v=score();
                if(v<=s||g()/4294967296.0<std::exp((s-v)/(1.8*(1-t/30000.)+.04)))s=v;
                else {w[k]^=flip;f[k]=old;}
                best=std::min(s,best);
            }
            if(!s){found++;printf("%d ",mode);for(U a:w){for(int k=0;k<8;k++)printf("%02x",int((a>>(8*k))&255));printf(" ");}puts("");}
        }
        printf("mode %d best %d found %d\n",mode,best,found);
    }
}
