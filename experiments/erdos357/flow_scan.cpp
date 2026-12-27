#include <array>
#include <vector>
#include <cstdio>
#include <algorithm>
#include <cstdint>
#include <bitset>
using namespace std;
using U=uint32_t;
vector<U> masks,avoid[256];
template<int Q> void layered(const vector<U>& word,const vector<U>& need,const vector<int>& active){
 constexpr int R=8*Q,r=5*Q;
 vector<vector<int>> G(active.size());
 for(unsigned i=0;i<active.size();i++)for(unsigned j=0;j<active.size();j++)
  if(!(need[active[i]]&word[active[j]]))G[i].push_back(j);
 for(int v:{4,16,64}){
  vector<bitset<64*R>> F(active.size()),B(active.size());
  for(unsigned i=0;i<active.size();i++){
   U x=word[active[i]];int y[r+256],s[r+257]={};
   for(int j=0;j<r;j++){y[j]=__builtin_ctz(x);x&=x-1;}
   for(int j=r;j<r+4*v;j++)y[j]=y[j-r]+R;
   for(int j=0;j<r+4*v;j++)s[j+1]=s[j]+y[j];
   for(int j=0;j<r;j++){
    F[i].set((v*R-(s[j+4*v]-s[j])%(v*R))%(v*R));
    B[i].set((s[j+v]-s[j])%(v*R));
   }
  }
  for(unsigned i=0;i<G.size();i++){
   auto &row=G[i];
   row.erase(remove_if(row.begin(),row.end(),[&](int j){return (F[i]&B[j]).any();}),row.end());
  }
  vector<int> d(G.size(),0);
  printf("v<=%d path counts on S1:",v);
  for(int k=1;k<=12;k++){
   auto old=d;int count=0;
   for(unsigned i=0;i<G.size();i++)for(int j:G[i])if(old[j]==k-1){d[i]=k;count++;break;}
   printf(" %d",count);if(!count)break;
  }
  puts("");
 }
}
template<int Q> void solve(){
 constexpr int R=8*Q,r=5*Q;
 int N=1;for(int i=0;i<Q;i++)N*=56;
 vector<U> need(N),word(N);
 vector<int> active;
 long long edges=0;
 for(int i=0;i<N;i++){
  U x=0;int a=i;
  for(int j=0;j<Q;j++){x|=masks[a%56]<<(8*j);a/=56;}
  word[i]=x;int y[r+3];
  for(int j=0;j<r;j++){y[j]=__builtin_ctz(x);x&=x-1;}
  for(int j=0;j<3;j++)y[j+r]=y[j]+R;
  U f=0;
  for(int j=0;j<r;j++)f|=1u<<((4*R-y[j]-y[j+1]-y[j+2]-y[j+3])%R);
  need[i]=f;int sz=1;
  for(int k=0;k<Q;k++)sz*=avoid[(f>>(8*k))&255].size();
  edges+=sz;if(sz)active.push_back(i);
 }
 printf("q=%d N=%d edges=%lld sources=%zu\n",Q,N,edges,active.size());
 layered<Q>(word,need,active);
 for(int step=1;step<100;step++){
  vector<int> next;
  for(int i:active)for(int j:active)if(!(need[i]&word[j])){next.push_back(i);break;}
  printf("%d %zu\n",step+1,next.size());
  if(next.empty())break;
  if(next.size()==active.size()){
   int i=next[0];for(int k=0;k<12;k++){
    printf("%08x ",word[i]);for(int j:active)if(!(need[i]&word[j])){i=j;break;}
   }puts("");break;
  }
  active.swap(next);
 }
}
int main(){
 for(U x=0;x<256;x++)if(__builtin_popcount(x)==5){masks.push_back(x);for(int y=0;y<256;y++)if(!(x&y))avoid[y].push_back(x);}
 solve<2>();solve<3>();solve<4>();
}
