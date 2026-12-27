#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using U=uint64_t;
using I=int64_t;
struct Edge{int j; I val=0;};
struct Word{U prefix=0, mask[16]={}; vector<Edge> out[4];};
int main(int argc,char**argv){
 int n; if(scanf("%d",&n)!=1)return 1;
 vector<Word> a(n+1);
 for(int i=0;i<n;i++){
  auto &w=a[i];int x[40];for(int &v:x)if(scanf("%d",&v)!=1)return 1;
  for(int t=0;t<(n==2865?40:30);t++)w.prefix|=U(1)<<x[t];
  for(int t=0;t<=24;t++){int s=0;for(int r=t;r<t+16;r++)s+=x[r];w.mask[s/64]|=U(1)<<(s%64);}
  for(auto &row:w.out){int m,j;if(scanf("%d",&m)!=1)return 1;while(m--){if(scanf("%d",&j)!=1)return 1;row.push_back({j});}row.push_back({n});}
 }
 for(auto &row:a[n].out)for(int j=0;j<=n;j++)row.push_back({j});
 I scale=1;
 for(int t=1;t<=18;t++){
  if(t==18 && argc>1){
   FILE *out=fopen(argv[1],"w");if(!out)return 3;
   for(auto &w:a)for(auto &row:w.out){
    for(auto e:row)fprintf(out,"%d %lld ",e.j,(long long)e.val);
    fprintf(out,"\n");
   }
   fclose(out);
  }
  vector<I> next;I mn=INT64_MAX,mx=0;
  for(int i=0;i<=n;i++)for(int h=0;h<4;h++)for(auto e:a[i].out[h]){
   I v=e.j==n?4*scale:0;
   for(int l=0;l<4;l++){
    U m=a[i].mask[4*h+3-l];
    for(auto k:a[e.j].out[l])if(!(m&a[k.j].prefix)){v+=k.val;break;}
   }
   next.push_back(v);mn=min(mn,v-4*e.val);mx=max(mx,v-4*e.val);
  }
  scale*=4;printf("%d %lld %lld %lld %.8f\n",t,(long long)mn,(long long)mx,(long long)scale,double(mn)/scale);
  if(t==18 && 2000*mn<(n==2865?515:503)*scale)return 2;
  int z=0;for(auto &w:a)for(auto &row:w.out){for(auto &e:row)e.val=next[z++];sort(row.begin(),row.end(),[](Edge x,Edge y){return x.val<y.val;});}
 }
}
