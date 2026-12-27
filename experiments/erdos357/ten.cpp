#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <vector>
using namespace std;
using U=uint64_t;
#ifndef PERIOD
#define PERIOD 10
#endif
constexpr int P=PERIOD;
struct Word{
 U w;vector<int> have,need[P];
 explicit Word(U x):w(x){
  int s[41]={},j=0;
  for(int i=0;i<64;i++)if(x>>i&1){have.push_back(i);s[j+1]=s[j]+i;j++;}
  assert(j==40);
  auto point=[&](int y){need[y/64].push_back(y%64);};
  for(int i=0;i<37;i++){int f=s[i+4]-s[i];have.push_back(64+f);point(64*P-f);}
  for(int i=0;i<25;i++){int g=s[i+16]-s[i];point(g%(64*P));int z=256*P-g;need[z/256].push_back(64+z%256);}
 }
 bool self(int k)const{for(int x:need[k])if(find(have.begin(),have.end(),x)!=have.end())return false;return true;}
};
vector<Word> a;
using V=vector<int>;
int off(int i,int j){return (j+4*i)%P;}
// All allowed ordered pairs, using inverted sets of target points and demands.
void pairs(int k,int r,const V& A,const V& B){
 int m=(B.size()+63)/64;
 vector<vector<U>> mask(640,vector<U>(m));
 for(int j=0;j<(int)B.size();j++){
  auto& b=a[B[j]];U bit=U(1)<<(j%64);
  for(int x:b.have)mask[x][j/64]|=bit;
  for(int x:b.need[r])mask[320+x][j/64]|=bit;
 }
 vector<U> bits(m);long long count=0;int sources=0;
 for(int i:A){
  auto& b=a[i];fill(bits.begin(),bits.end(),0);
  auto add=[&](int x){auto& row=mask[x];for(int j=0;j<m;j++)bits[j]|=row[j];};
  for(int x:b.need[k])add(x);
  for(int x:b.have)add(320+x);
  int available=B.size();for(U v:bits)available-=__builtin_popcountll(v);
  count+=available;sources+=available!=0;
 }
 printf("%d %d sources %d pairs %lld\n",k,r,sources,count);fflush(stdout);
}
int main(){
 int n;if(scanf("%d",&n)!=1)return 1;V types[P/5];a.reserve(n);
 for(int i=0;i<n;i++){
  unsigned long long w;if(scanf("%llu",&w)!=1)return 1;
  a.emplace_back(w);for(int p=0;p<P/5;p++)if(a.back().self(5*p))types[p].push_back(i);
 }
 printf("self %zu %zu\n",types[0].size(),types[1].size());fflush(stdout);
 if constexpr(P==10){for(int d:{1,3})pairs(off(1,1+d),off(1+d,1),types[1],types[0]);}
 else {printf("self 2,3 %zu %zu\n",types[2].size(),types[3].size());pairs(18,17,types[1],types[2]);}
}
