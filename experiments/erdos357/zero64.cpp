#include <cstdint>
#include <cstdio>
#include <vector>
using U=uint64_t;
struct Half {U word,need;};
U f[256][256],inside[256];
U swap32(U x){return (x>>32)|(x<<32);}
int main(){
    std::vector<int> base;
    for(int i=0;i<256;i++)if(__builtin_popcount(i)==5)base.push_back(i);
    for(int a:base)for(int b:base){
        int p[11]={},i=0;
        for(int x=a+256*b;x;x&=x-1){p[i+1]=p[i]+__builtin_ctz(x);i++;}
        for(i=0;i<5;i++){
            f[a][b]|=U(1)<<((64+p[i]-p[i+4])%64);
            if(i==1)inside[a]=f[a][b];
        }
    }
    std::vector<Half> lo,hi;
    for(int a:base)for(int b:base)for(int c:base)for(int d:base){
        U w=a+(U(b)<<8)+(U(c)<<16)+(U(d)<<24);
        U s=f[a][b]|swap32(f[b][c])|f[c][d]|swap32(inside[d]);
        if(!(w&s))lo.push_back({w,s});
        if(!((w<<32)&s))hi.push_back({w<<32,s});
    }
    long long pairs=0,count=0;
    for(auto a:lo)for(auto b:hi){
        if((a.need&b.word)|(b.need&a.word))continue;
        pairs++;
        U w=a.word|b.word;
        if(w&swap32(f[w>>56][w&255]|f[(w>>24)&255][(w>>32)&255]))continue;
        count++;
        for(int j=0;j<8;j++)printf("%02x",int((w>>(8*j))&255));
        puts("");
    }
    fprintf(stderr,"halves %zu %zu joined %lld zero %lld\n",lo.size(),hi.size(),pairs,count);
}
