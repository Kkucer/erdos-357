// Exhaustive cyclic search. A completed suffix forbids its reflected sum.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using Mask=uint64_t;
int n, r, y[70];
long long visits;
bool dfs(int k,Mask used,Mask freebits){
    ++visits;
    if(k==r){
        for(int i=0;i<5;i++) y[r+i]=y[i];
        for(int i=r-5;i<r;i++){
            int s=0;
            for(int v=1;v<=6;v++){
                s+=y[i+v-1];
                if(v>=4 && i+v>r && ((used>>((6*n-s)%n))&1)) return false;
            }
        }
        return true;
    }
    while(__builtin_popcountll(freebits)>=r-k){
        int x=__builtin_ctzll(freebits);
        freebits&=freebits-1;
        y[k]=x;
        Mask next=used|(Mask(1)<<x), ban=0;
        int s=0;
        for(int v=1;v<=6 && v<=k+1;v++){
            s+=y[k+1-v];
            if(v>=4) ban|=Mask(1)<<((6*n-s)%n);
        }
        if(!(ban&next) && dfs(k+1,next,freebits&~ban)) return true;
    }
    return false;
}
int main(int argc,char**argv){
    if(argc!=3) return 1;
    for(r=atoi(argv[1]);r<=atoi(argv[2]);r++){
        if(r<6 || r>32) return 1;
        n=2*r;visits=0;
        bool found=dfs(0,0,~Mask(0)>>(64-n));
        printf("r=%d visits=%lld found=%d",r,visits,found);
        if(found) for(int i=0;i<r;i++) printf(" %d",y[i]);
        puts("");fflush(stdout);
        if(found) break;
    }
}
