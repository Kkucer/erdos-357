#include <cstdio>
#include <random>
#include <cmath>
#include <algorithm>
using namespace std;
int main(int argc,char** argv){
 mt19937 gen(357);
 int y[2048],s[2048]={},seen[65536]={},stamp=0;
 for(int q:{5,6,7,8,9,10,11,12,13,15,16,17,19,21,23,25,27,29,31}){
  if(argc>1 && q!=atoi(argv[1]))continue;
  int r=5*q,R=8*q,b[64],best=999;
  auto score=[&](){
   int n=0;
   for(int i=0;i<q;i++)for(int t=b[i];t;t&=t-1)y[n++]=8*i+__builtin_ctz(t);
   for(int i=0;i<r+64;i++){
    if(i>=r)y[i]=y[i-r]+R;
    s[i+1]=s[i]+y[i];
   }
   int ans=0;
   for(int v:{1,4,16}){
    if(argc>2 && v>atoi(argv[2]))break;
    ++stamp;
    for(int i=0;i<r;i++)seen[(s[i+v]-s[i])%(R*v)]=stamp;
    for(int i=0;i<r;i++)ans+=(seen[R*v-1-(s[i+4*v]-s[i]-1)%(R*v)]==stamp)*(v==1?4:v==4?2:1);
   }
   return ans;
  };
  for(int rep=0;rep<(argc>1?3000:50)&&best;rep++){
   for(int i=0;i<q;i++)b[i]=31;
   int val=score();
   for(int t=0;t<10000&&best;t++){
    int k=gen()%q,old=b[k],x=gen()%8,z=gen()%8;
    if(((old>>x)^(old>>z))&1)b[k]^=(1<<x)|(1<<z);else continue;
    int f=score();
    if(f<best){best=f;if(f<5){printf("%d %d ",q,f);for(int i=0;i<q;i++)printf("%02x",b[i]);puts("");}}
    if(f<=val||gen()/4294967296.0<exp((val-f)/(3.0*(1-t/10000.)+.08)))val=f;else b[k]=old;
   }
  }
  printf("q=%d best=%d\n",q,best);
 }
}
