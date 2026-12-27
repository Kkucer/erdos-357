// Independent direct verification of the five-block obstruction.
#include <array>
#include <cassert>
#include <cstdio>
#include <set>
#include <vector>
#include <cstdint>
using namespace std;
using U=uint64_t;
struct Word {
  bool point[64]={},four[256]={};
  int f[37],g[25];
  explicit Word(U w){
    int s[41]={},j=0;
    for(int i=0;i<64;i++)if(w>>i&1){point[i]=true;s[j+1]=s[j]+i;j++;}
    assert(j==40);
    for(int i=0;i<37;i++){f[i]=s[i+4]-s[i];four[f[i]]=true;}
    for(int i=0;i<25;i++)g[i]=s[i+16]-s[i];
  }
  bool hit(const Word& b,int k)const{
    for(int x:f){int y=320-x-64*k;if(0<=y&&y<64&&b.point[y])return true;}
    for(int x:g){
      int y=x%320-64*k;if(0<=y&&y<64&&b.point[y])return true;
      int z=1280-x-256*k;if(0<=z&&z<256&&b.four[z])return true;
    }
    return false;
  }
};
set<U> seeds(){
  set<U> family;
  for(U w:{0xf29eec6eec6ef29eULL,0xf29eec9eec6ef29eULL,0xf29eec6ef26ef29eULL,
           0xf29eec9ef26ef29eULL,0x79e59e79e59e79e5ULL,0xe59e79e573d6e59eULL,0x73d6e59e79e59e79ULL}){
    assert(__builtin_popcountll(w)==40);
    for(int i=0;i<64;i+=8)for(int j=0;j<i;j+=8)
      for(U x=0;x<256;x++)if(__builtin_popcountll(x)==5)
        for(U y=0;y<256;y++)if(__builtin_popcountll(y)==5)
          family.insert((w&~((U(255)<<i)|(U(255)<<j)))|(x<<i)|(y<<j));
  }
  printf("family %zu\n",family.size());assert(family.size()==512659);
  U u=0x73ce9e79adb66db9ULL,r=0;
  for(int i=0;i<64;i++)if(u>>i&1)r|=U(1)<<((64-i)%64);
  family.insert(u);family.insert(r);
  return family;
}
#ifndef TEN_CHECK
int main(){
  auto family=seeds();
  vector<Word> v;
  for(U w:family){Word a(w);if(!a.hit(a,0))v.push_back(a);}
  printf("self %zu\n",v.size());assert(v.size()==12990);
  for(int k:{2,1}){
    int count=0;
    for(auto& a:v)for(auto& b:v)if(!a.hit(b,k)&&!b.hit(a,5-k))count++;
    printf("offset %d: %d\n",k,count);assert(count==(k==2?0:780));
  }
}
#endif
