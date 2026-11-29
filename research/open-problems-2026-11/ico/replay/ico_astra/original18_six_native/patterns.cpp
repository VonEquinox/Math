#include<bits/stdc++.h>
using namespace std;int p,q,z,hole;using V=vector<int>;
int pc(int x){return __builtin_popcount((unsigned)x);}
bool profile(const V& rows,int ncol){
 int n=rows.size();const int C[13]={0,0,1,2,4,6,9,12,16,18,20,22,24};
 for(int a=1;a<(1<<n);a++){int p=__builtin_popcount(a),deg[10]{};for(int i=0;i<n;i++)if(a>>i&1)for(int j=0;j<ncol;j++)deg[j]+=(rows[i]>>j)&1;sort(deg,deg+ncol,greater<int>());int e=0;for(int j=0;j<ncol;j++){e+=deg[j];if(e>C[p+j+1])return false;}}return true;}

bool weak(const V&A,int q){
 for(int i=0;i<A.size();i++)for(int j=0;j<i;j++){int f=A[i]&A[j];if(pc(f)<5)continue;
  for(int b=f;b;b=(b-1)&f)if(pc(b)==5){int hr=-1;for(int k=0;k<A.size();k++)if(k!=i&&k!=j){int e=b&~A[k],n=pc(e);if(!n)return false;if(n==1){if(hr>=0&&hr!=e)return false;hr=e;}}}}
 return true;
}
int main(int ac,char**av){assert(ac==5);z=atoi(av[1]);p=atoi(av[2]);q=18-z-p;int need=30-z;hole=p*q-need;assert(hole>=0&&p<=q&&p<=7&&q<10);ofstream out(av[3]);bool use=atoi(av[4]);V ms(q);int spp=1<<p;map<V,int>kept;long long col=0,ord=0,raw=0,lost=0;auto gen=[&](auto&&gen,int j,int mn,int left)->void{if(j==q){
  if(left)return;col++;V rows(p),deg(p),M=ms;for(int a=0;a<p;a++)for(int b=0;b<q;b++)if(!(ms[b]>>a&1))rows[a]|=1<<b,deg[a]++;if(!is_sorted(deg.begin(),deg.end()))return;ord++;for(int&x:M)x=(spp-1)^x;if(!weak(rows,q)||!weak(M,p)||!profile(rows,q))return;
  V a(p);iota(a.begin(),a.end(),0);V best;do{bool ok=true;for(int i=0;i<p;i++)if(deg[i]!=deg[a[i]])ok=false;if(!ok)continue;V B;for(int m:ms){int n=0;for(int t=0;t<p;t++)n|=((m>>a[t]&1)<<t);B.push_back(n);}sort(B.begin(),B.end());if(best.empty()||best>B)best=B;}while(next_permutation(a.begin(),a.end()));if(kept.count(best))return;kept[best]=1;
  out<<p<<" "<<q;for(int m:best)out<<" "<<((spp-1)^m);out<<"\n";return;}
  for(int n=mn;n<spp;n++)if(pc(n)<=left){ms[j]=n;gen(gen,j+1,n,left-pc(n));}
 };gen(gen,0,0,hole);cout<<"PASS exact graph masks at N=18 after native no-K3,5 and unique four-of-five restrictions z,p,q "<<z<<" "<<p<<" "<<q<<" colorder "<<col<<" degreeorder "<<ord<<" distinct S_p x S_q "<<kept.size()<<endl;}
