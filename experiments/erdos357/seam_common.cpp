// Search after moving common points into the retained set.
#include <algorithm>
#include <array>
#include <cstdio>
#include <random>
#include <vector>
using namespace std;
using V=vector<int>;
struct Type{int t,g,b;V common;vector<V> opts;};
vector<Type> types;
int seen[30000],stamp;
bool ok(const V& Y,const array<V,4>& X,int mask){
 int a[70],n=0;++stamp;
 for(int x:Y)a[n++]=x;
 for(int j=0;j<4;j++)if(mask>>j&1)for(int x:X[j])a[n++]=x;
 for(int j=1;j<n;j++)for(int i=0;i<j;i++){
  int d=abs(a[j]-a[i]);if(seen[d]==stamp)return false;seen[d]=stamp;
 }
 return true;
}
void gen(){
 for(int t=2;t<=7;t++)for(int g=t+3;g<=t+7;g++){
  vector<V> sums[120];
  for(int m=1;m<(1<<(g-1));m++)if(__builtin_popcount(m)==t){
   V x;int z=0;for(int j=1;j<g;j++)if(m>>(j-1)&1)x.push_back(z+=j);
   x.pop_back();sums[z].push_back(x);
  }
  for(int b=1;b<120;b++)if(sums[b].size()==2||sums[b].size()==3){
   Type T{t,g,b,{},sums[b]};
   // Common points are compared by rank, prior to restoring the base slope.
   for(int j=0;j<t-1;j++)if(all_of(T.opts.begin(),T.opts.end(),[&](const V& v){return v[j]==T.opts[0][j];}))T.common.push_back(j);
   types.push_back(T);
  }
 }
}
int main(int argc,char**){gen();mt19937 rng(357);int count=0;
 for(int trial=0;trial<30000000;trial++){
  int s=1+rng()%3,g=105+rng()%130,first=g,x=0;V Y;array<vector<V>,4> O;array<V,4>X;int b[4],t[4],a[5];
  int lo=(g+1)/2,hi=2*g/3;
  for(int i=0;i<=4;i++){
   a[i]=g;Y.insert(Y.end(),{x,x+g,x+2*g+s});x+=2*g+s;
   if(i==4)break;
   auto &T=types[rng()%types.size()];t[i]=T.t;b[i]=T.t*(g+s)+T.b;
   for(int j:T.common)Y.push_back(x+(j+1)*(g+s)+T.opts[0][j]);
   for(auto &v:T.opts){V row;for(int j=0;j<T.t-1;j++)if(!binary_search(T.common.begin(),T.common.end(),j))row.push_back(x+(j+1)*(g+s)+v[j]);O[i].push_back(row);}
   x+=b[i];g+=s+T.g;
  }
  lo=max(lo,(g+s+1)/2);int d=lo;
  for(;d<=hi;d++){
   int z=0,i=0;for(;i<5;i++){
    if(z%d+a[i]>=2*d||z%d+2*a[i]+s<3*d)break;
    if(i<4)z+=2*a[i]+s+b[i];
   }if(i==5)break;
  }
  if(d>hi||!ok(Y,X,0))continue;
  count++;bool legal=false,witness=false;
  int total=1;for(auto& v:O)total*=v.size();
  for(int m=0;m<total;m++){
   int k=m;for(int j=0;j<4;j++){X[j]=O[j][k%O[j].size()];k/=O[j].size();}
   if(ok(Y,X,15)){legal=true;break;}
   if(!witness){int j=0;for(;j<4;j++)if(!ok(Y,X,15^(1<<j)))break;witness=j==4;}
  }
  if(witness&&!legal){
   bool unary=false;
   for(int j=0;j<4;j++)for(auto& row:O[j]){X[j]=row;if(!ok(Y,X,1<<j))unary=true;}
   if(argc>1&&unary)continue;
   printf("found %d %d d %d s %d first %d\n",trial,count,d,s,first);for(int i=0;i<4;i++)printf("%d %d %d\n",a[i+1],t[i],b[i]);return 0;}
 }printf("tested %d\n",count);return 0;
}
