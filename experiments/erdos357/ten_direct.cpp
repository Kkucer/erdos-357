#define TEN_CHECK
#include "pair_check.cpp"
// Raw coordinates: odd source at block 1 and even source at 4 or 2.
struct Test{U points,forbidden;array<U,4> sums={},reject={};};
bool self(const Word& a,int i){
 for(int x:a.g)if(a.point[(x+15*64*i)%640 %64] && (x+15*64*i)%640<64)return true;
 // Four-sums lie in [6,246], sixteen-sums in [120,888]; neither negative match can land on itself.
 return false;
}
Test make(U w,const Word& a,int i,int j){
 Test t{w,0};
 for(int x:a.f){
  t.sums[x/64]|=U(1)<<(x%64);
  int y=(6400-256*i-x-64*j)%640;if(y<64)t.forbidden|=U(1)<<y;
 }
 for(int x:a.g){
  int y=(1024*i+x-64*j+640)%640;if(y<64)t.forbidden|=U(1)<<y;
  int z=(25600-1024*i-x-256*j)%2560;if(z<256)t.reject[z/64]|=U(1)<<(z%64);
 }
 return t;
}
int main(){
 auto family=seeds();
 for(int j:{4,2}){
  vector<Test> odd,even;
  for(U w:family){Word a(w);if(!self(a,1))odd.push_back(make(w,a,1,j));if(!self(a,j))even.push_back(make(w,a,j,1));}
  assert(odd.size()==76329&&even.size()==92837);
  long long left=0,allowed=0;
  for(auto& x:odd)for(auto& y:even){
   if((x.points&y.forbidden)|(y.points&x.forbidden))continue;
   left++;U hit=0;
   for(int b=0;b<4;b++)hit|=(x.reject[b]&y.sums[b])|(y.reject[b]&x.sums[b]);
   allowed+=hit==0;
  }
  printf("1 -> %d: after point tests %lld, after four tests %lld\n",j,left,allowed);
  assert(allowed==(j==4?0:238250));
 }
}
