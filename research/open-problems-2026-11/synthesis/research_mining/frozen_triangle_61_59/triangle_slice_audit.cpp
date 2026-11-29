// Exact support audit for circular shadows of three and four triangles.
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <iostream>
#include <vector>
#include <unordered_set>
#include <functional>
#include <iomanip>
using namespace std;
using M=uint32_t;
int pc(M a){return __builtin_popcount(a);}
const M ALL=(1u<<27)-1;
struct Cube{M m,e;};
vector<Cube> cubes3;
array<M,9> slice3{};
vector<M> any3[10], disk3[10];
unordered_set<M> lookupAny[10], lookupDisk[10];
int audit3(){
 for(int p=0;p<3;p++)for(int q=0;q<3;q++)for(int r=0;r<3;r++){
  Cube u{0,0};
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){
   M d=1u<<(9*a+3*b+c);
   slice3[a]|=d;slice3[3+b]|=d;slice3[6+c]|=d;
   if(a==p||b==q||c==r)continue;
   int t=(a>p? a-1:a)+(b>q? b-1:b)+(c>r? c-1:c);
   u.m|=d;if(t%2==0)u.e|=d;
  }
  cubes3.push_back(u);
 }
 for(M u=0;u<=ALL;++u){
  int h=pc(u);
  if((h>0&&h<3)||h>9)continue;
  int bound=27-h;
  for(int i=0;i<3;++i){
   int l=0;for(int j=0;j<3;++j)if(!(u&slice3[3*i+j]))l+=3;
   bound=min(bound,27-h-l);
  }
  if(bound<18)continue;
  bool ok=true,disk=true;
  for(auto [m,e]:cubes3){
   M w=m&u;
   if(pc(w)==1){ok=false;break;}
   if(w&&((w&e)==0||(w&~e)==0))disk=false;
  }
  if(!ok)continue;
  any3[h].push_back(u);lookupAny[h].insert(u);
  if(disk){disk3[h].push_back(u);lookupDisk[h].insert(u);}
 }
 for(int h=0;h<=9;h++)cout<<"3D "<<h<<" free unsigned="<<any3[h].size()<<" disk="<<disk3[h].size()<<'\n';
 return 0;
}
M permute(M x,array<int,3> cs,array<array<int,3>,3> ps){
 M out=0;
 for(int i=0;i<27;i++)if(x&(1u<<i)){
  int v[3]={i/9,i/3%3,i%3}, val=0;
  for(int a=0;a<3;a++)val=3*val+ps[a][v[cs[a]]];
  out|=1u<<val;
 }
 return out;
}
vector<M> representatives(const vector<M>& X){
 vector<M> rep;
 unordered_set<M> seen;
 vector<array<int,3>> perms;
 array<int,3> a{0,1,2};
 do{perms.push_back(a);}while(next_permutation(a.begin(),a.end()));
 for(M x:X)if(!seen.count(x)){
  rep.push_back(x);
  for(auto c:perms)for(auto p:perms)for(auto q:perms)for(auto r:perms)
   seen.insert(permute(x,c,{p,q,r}));
 }
 return rep;
}
M insert(M x,int axis,int value){
 if(axis==0)return (x>>(9*value))&511u;
 if(axis==1){
  x>>=3*value;
  return (x&7u)|(((x>>9)&7u)<<3)|(((x>>18)&7u)<<6);
 }
 M y=0; x>>=value;
 for(int i=0;i<9;i++) y|=((x>>(3*i))&1u)<<i;
 return y;
}
int bound3(M x){
 int loss=0;
 for(int i=0;i<3;i++){
  int n=0;for(int j=0;j<3;j++)if(!(x&slice3[3*i+j]))n+=3;
  loss=max(loss,n);
 }
 return 27-pc(x)-loss;
}
bool consistent(array<M,3> layers,bool disk){
 for(int axis=0;axis<3;axis++){int total=0;for(int v=0;v<3;v++){
  M a=insert(layers[0],axis,v)|(insert(layers[1],axis,v)<<9)|(insert(layers[2],axis,v)<<18);
  int h=pc(a);
  if(h>9)return false;
  if(!(disk?lookupDisk[h]:lookupAny[h]).count(a))return false;
  total+=bound3(a);
 } if(total<(disk?60:62))return false; }
 return true;
}
bool signable(array<M,3> a){
 int id[81],n=0;
 for(int i=0;i<81;i++)id[i]=(a[i/27]>>(i%27)&1)?n++:-1;
 vector<pair<M,M>> cls;
 for(int axis=0;axis<4;axis++)for(int v=0;v<3;v++)
 for(auto [m,e]:cubes3){
  M U=0,V=0;
  for(int i=0;i<27;i++)if(m>>i&1){
   int w[3]={i/9,i/3%3,i%3},k=0,index=0;
   for(int j=0;j<4;j++)index=3*index+(j==axis?v:w[k++]);
   if(id[index]>=0){ M bit=1u<<id[index];U|=bit;if(e>>i&1)V|=bit; }
  }
  if(U) cls.emplace_back(U,V);
 }
 // Unit propagation on the two forbidden monochromatic assignments per cube.
 function<bool(M,M)> dfs=[&](M done,M vals){
  for(;;){
   M f=0,v=0;
   for(auto [s,e]:cls){
    M d=s&done, c=d&(vals^e), left=s&~done;
    if(!left){if(!c||c==d)return false;continue;}
    if(pc(left)==1){
     if(!c||c==d){
      M want=(!c?(~e&left):(e&left));
      if((f&left)&&((v&left)!=want))return false;
      f|=left;v|=want;
     }
    }
   }
   if(!f)break;
   done|=f;vals|=v;
  }
  if(pc(done)==n)return true;
  M free=((1u<<n)-1)&~done, bit=free&(-free);
  return dfs(done|bit,vals)||dfs(done|bit,vals|bit);
 };
 return dfs(1,0);
}
void print(array<M,3> a){
 for(int s=0;s<3;s++) for(int i=0;i<27;i++)if(a[s]>>i&1)
  cout<<s<<i/9<<i/3%3<<i%3<<",";
 cout<<"\n";
}
int main(){
 audit3();
 int ci=0;
 const vector<int> expected{0,0,0,0,0,0,1,0,1,15,2,3,15,0,0,0,0,0,0,0,0,0};
 for(auto [h,i,j,disk]:{array<int,4>{0,5,5,0},{3,5,5,0},{5,5,5,0},{5,5,6,0},{5,5,7,0},{5,6,6,0},{5,5,8,0},{5,6,7,0},{6,6,6,0},{5,5,9,0},{5,6,8,0},{5,7,7,0},{6,6,7,0},{0,6,6,1},{3,6,6,1},{6,6,6,1},{6,6,7,1},{6,6,8,1},{6,7,7,1},{6,6,9,1},{6,7,8,1},{7,7,7,1}}){
  auto &A=disk?disk3[h]:any3[h]; auto &B=disk?disk3[i]:any3[i]; auto &C=disk?disk3[j]:any3[j];
  auto reps=representatives(A);
  int count=0,sgn=0;
  array<M,3> witness{};
  for(M x:reps)for(M y:B)for(M z:C){
   if(i==j&&y>z)continue;
   array<M,3> a{x,y,z};
   if(bound3(x)+bound3(y)+bound3(z)<(disk?60:62))continue;
   if(!consistent(a,disk))continue;
   count++;
   if(disk||signable(a)){sgn++;witness=a;}
  }
  cout<<"4D sizes "<<h<<i<<j<<" disk="<<disk<<" orbit reps of layer0="<<reps.size()<<" joint="<<count<<" signed="<<sgn<<" witness=";
  print(witness);
  if(ci>=(int)expected.size()||count!=expected[ci++]||sgn!=0)
   throw runtime_error("unexpected 4D support count");
 }
 if(ci!=(int)expected.size())throw runtime_error("missing 4D case");
 cout<<"PASS: no >=62 unrestricted or >=60 disk-contained contacts"<<endl;
}
