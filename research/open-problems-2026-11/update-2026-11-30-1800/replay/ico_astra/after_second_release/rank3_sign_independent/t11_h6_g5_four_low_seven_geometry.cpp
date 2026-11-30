// Scope: any seven native points injected into a simple 3-polytope with eight
// vertices and six genuine coordinate facets; planar projection kept separately.
#include <bits/stdc++.h>
using namespace std; using U=uint32_t;
struct Pn{U p,n,z;} A[30][30][30];long long n7=0,nfixed=0,mob=0,pl=0;
static bool reverse_order=false;
void emit(const array<int,7>& J,U full,vector<U>& F,U M){
 vector<U> R=F;if(M)R.push_back(M);sort(R.begin(),R.end());
 int once[15],cnt=0;U un=0;for(int a=0,k=0;a<6;a++)for(int b=a+1;b<6;b++,k++){
  int c=__builtin_popcount(R[a]&R[b]);if(c>2)return;
  if(c==1){once[cnt++]=k;un|=(1U<<a)|(1U<<b);}
 }
 if(cnt!=3||__builtin_popcount(un)!=3)return;
 U missing=0; for(int i=0;i<7;i++){
  U x=0;for(int k=0;k<6;k++)if(R[k]>>i&1)x|=1U<<k;
  if(x==un)return;
 }
 if(M)mob++;else nfixed++;
 cout<<full<<' '<<M;for(U x:R)cout<<' '<<x;cout<<'\n';
}
void eval(const array<int,7>& J,U full){
 ++n7;vector<U> F; bool alive=false;
 for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int c=b+1;c<7;c++){
  const auto& S=A[J[a]][J[b]][J[c]];
  if(!(full&(S.p|S.n))){cout<<full<<" 0\n";pl++;return;}
  if((full&S.p)&&(full&S.n))continue;
  U w=0;for(int k=0;k<7;k++)if(S.z>>J[k]&1)w|=1U<<k;
  F.push_back(w);
 }
 sort(F.begin(),F.end());F.erase(unique(F.begin(),F.end()),F.end());
 vector<U>E;for(U a:F)for(U b:F)if(__builtin_popcount(a&b)==2)E.push_back(a&b);
 sort(E.begin(),E.end());E.erase(unique(E.begin(),E.end()),E.end());
 F.erase(remove_if(F.begin(),F.end(),[](U x){return __builtin_popcount(x)>5;}),F.end());
 if(F.size()<5)return;
 if(reverse_order)reverse(F.begin(),F.end());
 array<int,7>D{};vector<U> R;
 auto rec=[&](auto&& self,int z){
   if(R.size()==5){
    U m=0;for(int j=0;j<7;j++)if(D[j]==2)m|=1U<<j;else if(D[j]!=3)return;
    int s=__builtin_popcount(m);
    if(s==2&&binary_search(E.begin(),E.end(),m))emit(J,full,R,m);
    if(s>=3&&find(F.begin()+z,F.end(),m)!=F.end()){R.push_back(m);emit(J,full,R,0);R.pop_back();}
    return;
   }
   if(R.size()+F.size()-z<5)return;
   for(int k=z;k<(int)F.size();k++){
    U a=F[k];bool admiss=true;
    for(int j=0;j<7;j++)if((a>>j&1)&&D[j]==3){admiss=false;break;}
    if(!admiss)continue;
    for(int j=0;j<7;j++)D[j]+=a>>j&1;R.push_back(a);
    self(self,k+1);
    R.pop_back();for(int j=0;j<7;j++)D[j]-=a>>j&1;
   }
 };
 rec(rec,0);
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int i,j,k;U p,q,z;while(cin>>i>>j>>k>>p>>q>>z)A[i][j][k]={p,q,z};
 U mask=argc>1?stoul(argv[1]):(1U<<30)-1;
 reverse_order=argc>2;
 vector<int> I;for(int i=0;i<30;i++)if(mask>>i&1)I.push_back(i);
 array<int,7>J;
 auto go=[&](auto&& self,int d,int i,U s)->void{
  if(d==7){eval(J,s);return;}
  for(int k=i;k<=(int)I.size()+d-7;k++){J[d]=I[k];self(self,d+1,k+1,s|(1U<<I[k]));}
 };go(go,0,0,0);
 cerr<<"seven="<<n7<<" fixed="<<nfixed<<" mobile="<<mob<<" planar="<<pl<<"\n";
}
