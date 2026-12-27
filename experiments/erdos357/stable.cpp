#define main old_search
#include "seam_common.cpp"
#undef main
#include <cstdint>
using Rows=vector<V>;
bool safe(const V& y,const V& r){
 static uint64_t mark[60000],id=0; ++id;
 for(int j=1;j<(int)y.size();j++)for(int i=0;i<j;i++)mark[abs(y[j]-y[i])]=id;
 for(int j=0;j<(int)r.size();j++){
  auto check=[&](int x){auto& z=mark[abs(x-r[j])];if(z==id)return false;z=id;return true;};
  for(int x:y)if(!check(x))return false;
  for(int i=0;i<j;i++)if(!check(r[i]))return false;
 }return true;
}
bool stabilize(V& y,vector<Rows>& O){
 for(;;){
  int left=0;bool changed=false;
  for(auto& o:O){
   o.erase(remove_if(o.begin(),o.end(),[&](const V& r){return !safe(y,r);}),o.end());
   if(o.empty())return false;
   V row=o[0];for(int x:row)if(all_of(o.begin(),o.end(),[&](const V& r){return binary_search(r.begin(),r.end(),x);})){
    y.push_back(x);changed=true;for(auto& r:o)r.erase(lower_bound(r.begin(),r.end(),x));
   }
   left+=o.size()>1;
  }
  if(left<4)return false;
  if(!changed)return true;
 }
}
bool solve(const V& y,vector<Rows>& O,int j,V& chosen,int limit){
 if(j==(int)O.size())return true;
 int old=chosen.size();
 for(auto& row:O[j]){
  chosen.insert(chosen.end(),row.begin(),row.end());
  bool possible=true;
  if(j<limit||limit==4)possible=safe(y,chosen);
  else for(int i=0;i<j&&possible;i++)for(int l=0;l<i&&possible;l++){
   V sub=row;for(int a:{i,l})sub.insert(sub.end(),O[a][0].begin(),O[a][0].end());
   possible=safe(y,sub);
  }
  if(possible){swap(O[j][0],row);bool yes=solve(y,O,j+1,chosen,limit);swap(O[j][0],row);if(yes)return true;}
  chosen.resize(old);
 }return false;
}
int main(int argc,char**argv){gen();int N=argc>1?atoi(argv[1]):5;mt19937 rng(357+N);int count=0,stable=0;
 if(N<4||N>7)return 1;
 for(int trial=0;trial<10000000;trial++){
  int s=1+rng()%2,g=125+rng()%175,x=0;V Y,a,b,t;vector<Rows> O;vector<int> ds;
  for(int d=(g+N*7+1)/2;d<=2*g/3;d++)ds.push_back(d);
  vector<Type*> seq;
  for(int i=0;i<=N&&!ds.empty();i++){
   ds.erase(remove_if(ds.begin(),ds.end(),[&](int d){return g+s>2*d||x%d+g>=2*d||x%d+2*g+s<3*d;}),ds.end());
   a.push_back(g);Y.insert(Y.end(),{x,x+g,x+2*g+s});x+=2*g+s;
   if(i==N||ds.empty())break;
   auto &T=types[rng()%types.size()];seq.push_back(&T);t.push_back(T.t);b.push_back(T.t*(g+s)+T.b);
   x+=b.back();g+=s+T.g;
  }
  if(ds.empty())continue;
  V z; if(!safe(z,Y))continue;
  for(int i=0;i<N;i++){
   auto& T=*seq[i];Rows rows;
   for(auto& v:T.opts){V r;for(int j=0;j<T.t-1;j++)r.push_back(Y[3*i+2]+(j+1)*(a[i]+s)+v[j]);rows.push_back(r);}O.push_back(rows);
  }
  count++;if(!stabilize(Y,O))continue;stable++;
  if(solve(Y,O,0,z,4)||!solve(Y,O,0,z,3))continue;
  printf("trial %d retained %d stable %d d %d s %d first %d\n",trial,count,stable,ds[0],s,a[0]);
  for(int i=0;i<N;i++)printf("%d %d %d\n",a[i+1],t[i],b[i]);return 0;
 }printf("retained %d stable %d\n",count,stable);
}
