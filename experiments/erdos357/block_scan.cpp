#include <cstdio>
#include <vector>
#include <cstdint>
using namespace std;
int main(){
 vector<int> L;
 for(int i=0;i<256;i++)if(__builtin_popcount(i)==5)L.push_back(i);
 int h=0,c=0,d=0;
 for(int a:L)for(int b:L)for(int e:L)for(int f:L){
  unsigned Y=a+(b<<8)+(e<<16)+(unsigned(f)<<24);
  int y[85],s[86]={};unsigned t=Y;
  for(int i=0;i<20;i++){y[i]=__builtin_ctz(t);t&=t-1;}
  bool ok=true;
  for(int i=0;i<23;i++){
   if(i>=20)y[i]=y[i-20]+32;
   s[i+1]=s[i]+y[i];
   if(i>=3 && ((Y>>((s[i-3]-s[i+1])&31))&1)){ok=false;break;}
  }
  if(!ok)continue;
  h++;
  for(int i=23;i<84;i++){y[i]=y[i-20]+32;s[i+1]=s[i]+y[i];}
  for(int v:{4,16}){
   for(int i=0;i<20 && ok;i++)for(int j=0;j<20;j++)if((s[i+4*v]-s[i]+s[j+v]-s[j])%(32*v)==0){ok=false;break;}
   if(!ok)break;
   if(v==4)c++;else {d++;if(d<=10)printf("%08x\n",Y);}
  }
 }
 printf("survive 1,2,3: %d %d %d\n",h,c,d);
}
