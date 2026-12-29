// clang++ -O3 -std=c++17 scan.cpp -o scan
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr int N=1<<21;
int32_t pot[N];
U ac[4096][64],bc[1024][64];
bool ab[4096][1024];
struct Sums {
    __uint128_t s[13]{};
    Sums(int m=0,int off=0){
        for(int i=m;i;i&=i-1){
            int t=0,k=0;
            for(int j=i;j;j&=j-1){
                t+=__builtin_ctz(j)+off;
                if(t>=128)break; // the other stream has sum <128
                s[++k]|=__uint128_t(1)<<t;
            }
        }
    }
};
Sums x[4096],y[1024],z[4096];
void masks(){
    // Common shift: add 9 to A offsets (-9), 12 to B (-9), 18 to C (-11).
    for(int i=0;i<4096;i++) x[i]=Sums(i),z[i]=Sums(i,7);
    for(int i=0;i<1024;i++) y[i]=Sums(i,3);
    for(int i=0;i<4096;i++) for(int j=0;j<1024;j++){
        ab[i][j]=true;
        for(int k=1;k<=3;k++) if(x[i].s[4*k]&y[j].s[3*k]) ab[i][j]=false;
    }
    for(int i=0;i<4096;i++) for(int j=0;j<4096;j++){
        bool ok=true;
        for(int k=1;k<=6;k++) if(x[i].s[2*k]&z[j].s[k]) ok=false;
        if(ok) ac[i][j&63]|=U(1)<<(j>>6);
        if(i<1024){
            ok=true;
            for(int k=1;k<=3;k++) if(y[i].s[3*k]&z[j].s[2*k]) ok=false;
            if(ok) bc[i][j&63]|=U(1)<<(j>>6);
        }
    }
}
int pc(int i){return __builtin_popcount(i);}
// Minimal nonnegative potential, computed without external data. For each
// source, maximize reward - 51 + potential(target) over all outgoing edges.
void generate(const vector<char>& valid){
    for(int t=1;;t++){
        vector<int> best(N);
        for(int h=0;h<N;h+=64){
            U ge[43]={};
            for(int c=0;c<64;c++) if(valid[h+c]) ge[4*pc(c)+pot[h+c]]|=U(1)<<c;
            for(int l=40;l>=0;l--) ge[l]|=ge[l+1];
            if(!ge[0])continue;
            for(int a=(h>>12)*8;a<(h>>12)*8+8;a++)for(int b=((h>>6)&63)*16;b<((h>>6)&63)*16+16;b++){
                if(!ab[a][b])continue;
                int v=((a&511)<<12)|((b&63)<<6);
                int base=51-4*pc(a>>9)-8*pc(b>>6);
                if(base>=41)continue;
                for(int c=0;c<64;c++)if(valid[v+c]){
                    U mask=ac[a][c]&bc[b][c];
                    int& r=best[v+c];
                    while(base+r<41&&(mask&ge[base+r+1])) ++r;
                }
            }
        }
        assert(*max_element(best.begin(),best.end())<=17);
        if(equal(best.begin(),best.end(),pot)){
            printf("potential %d rounds, valid %ld\n",t,long(count(valid.begin(),valid.end(),1)));
            return;
        }
        copy(best.begin(),best.end(),pot);
    }
}
int main(){
    masks();
    vector<char> live(N);
    for(int i=0;i<N;i++){
        int a=i>>12,b=(i>>6)&63,c=i&63;
        live[i]=ab[a][b]&&(ac[a][c]&bc[b][c]&1);
    }
    generate(live);
    bool dump=false;
    for(int t=0;;t++){
        vector<char> next(N);
        long long edges=0;
        for(int h=0;h<N;h+=64){
            U tab[70]={},hit=0;
            for(int c=0;c<64;c++) if(live[h+c]) tab[4*pc(c)+pot[h+c]]|=U(1)<<c;
            if(!t) for(int l=67;l>=0;l--) tab[l]|=tab[l+1];
            for(int a=(h>>12)*8;a<(h>>12)*8+8;a++)for(int b=((h>>6)&63)*16;b<((h>>6)&63)*16+16;b++){
                if(!ab[a][b])continue;
                int v=((a&511)<<12)|((b&63)<<6);
                int base=51-4*pc(a>>9)-8*pc(b>>6);
                for(int c=0;c<64;c++)if(live[v+c]){
                    U mask=ac[a][c]&bc[b][c];
                    int q=base+pot[v+c];
                    if(!t)assert(!(mask&tab[q+1]));
                    if(U w=mask&tab[q]){
                        hit|=w;
                        edges+=__builtin_popcountll(w);
                        if(dump)for(;w;w&=w-1) printf("%d %d %d -> %d %d %d\n",a&511,b&63,c,a>>3,b>>4,__builtin_ctzll(w));
                    }
                }
            }
            for(;hit;hit&=hit-1) next[h+__builtin_ctzll(hit)]=1;
        }
        printf("%d %ld %lld\n",t,long(count(next.begin(),next.end(),1)),edges);
        if(dump)break;
        if(live==next){assert(t==8&&edges==174);dump=true;}
        live.swap(next);
    }
}
