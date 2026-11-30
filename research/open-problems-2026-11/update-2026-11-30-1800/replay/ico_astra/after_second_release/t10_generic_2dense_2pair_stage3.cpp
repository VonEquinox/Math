#include <iostream>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
using namespace std;
using V=array<int,3>;
V cr(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int det(V a,V b,V c){return dot(cr(a,b),c);}
bool zero(V a){return !a[0]&&!a[1]&&!a[2];}
V neg(V a){for(int&z:a)z=-z;return a;}
int vals(V a,int i){return i<3?a[i]:-a[0]-a[1]-a[2];}
bool uniform(initializer_list<int> z){int a=*z.begin();for(int x:z)if(!x||(x<0)!=(a<0))return false;return true;}
V Ax[6];vector<V> X;vector<array<V,3>> B;int occ[4]={};map<int,long long>C;map<int,int>M;
void test(V x,V y,V w,int q){
 int ww[4];for(int i=0;i<4;i++)ww[i]=occ[i]+(vals(x,i)==0)+(vals(y,i)==0)+(vals(w,i)==0);
 if(ww[0]!=5||ww[1]!=5||min(ww[2],ww[3])<3||max(ww[2],ww[3])>5||ww[2]+ww[3]<7)return;
 C[q*10]++;X.push_back(x);X.push_back(y);X.push_back(w);
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
  auto z=cr(X[i],X[j]);if(zero(z))continue;
  int a=0,b=0,c=0;
  for(auto y:X){int k=dot(y,z);a+=k>0;b+=k<0;c+=!k;}
  if(min(a,b)<2||c>5){X.pop_back();X.pop_back();X.pop_back();return;}
 }
 C[q*10+1]++;int N=0,sh[4]={};
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
  auto a=X[i],b=X[j];if(!zero(cr(a,b))||dot(a,b)>=0)continue;
  N++;for(int h=0;h<4;h++)sh[h]+=!vals(a,h)&&!vals(b,h);
 }
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){
  auto a=X[i],b=X[j],c=X[k];if(det(a,b,c)||zero(cr(a,b)))continue;
  bool w=false;for(auto g:Ax)if(det(a,b,g)){w=uniform({det(b,c,g),-det(a,c,g),det(a,b,g)});break;}
  if(w){N++;for(int h=0;h<4;h++)sh[h]+=!vals(a,h)&&!vals(b,h)&&!vals(c,h);}
 }
 if(min(sh[0],sh[1])<3||min(sh[2],sh[3])<2){X.pop_back();X.pop_back();X.pop_back();return;}
 C[q*10+2]++;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)for(int m=k+1;m<10;m++){
  auto a=X[i],b=X[j],c=X[k],d=X[m];if(uniform({det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c)}))N++;
 }
 if(N>M[q]){M[q]=N;cerr<<"new maximum "<<q<<" "<<N<<"\n";}
 if(N>=19){
  C[q*10+3]++;
  cout<<"C "<<q<<" "<<N;
  for(int a=0;a<4;a++)cout<<" "<<sh[a];
  for(auto z:X)for(int a:z)cout<<" "<<a;
  cout<<"\n";
 }
 X.pop_back();X.pop_back();X.pop_back();
}
void gen(int i,int tot){
 if(i==6){
  if(tot!=7)return;
  for(auto [x,y,w]:B){
   int z=0;for(int i=0;i<4;i++)if(!vals(x,i)||!vals(y,i)||!vals(w,i))z++;
   test(x,y,w,z);
  }return;
 }
 for(int p=0;p<=3;p++)for(int q=0;q<=3-p;q++){
  if(tot+p+q>7||tot+p+q+3*(5-i)<7)continue;
  for(int h=0;h<4;h++)if(!vals(Ax[i],h))occ[h]+=p+q;
  for(int k=0;k<p;k++)X.push_back(Ax[i]);for(int k=0;k<q;k++)X.push_back(neg(Ax[i]));
  gen(i+1,tot+p+q);
  for(int k=0;k<p+q;k++)X.pop_back();
  for(int h=0;h<4;h++)if(!vals(Ax[i],h))occ[h]-=p+q;
 }
}
int main(){
 int k=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){V z{};if(i<3)z[i]=1;if(j<3)z[j]=-1;Ax[k++]=z;}
 V v,w,x;while(cin>>v[0]>>v[1]>>v[2]>>w[0]>>w[1]>>w[2]>>x[0]>>x[1]>>x[2])B.push_back({v,w,x});gen(0,0);
 for(auto [a,b]:C)cout<<a<<":"<<b<<" ";cout<<"\n";
 for(auto [a,b]:M)cout<<"free type "<<a<<" max positive circuits "<<b<<"\n";
}
