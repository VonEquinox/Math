// Fourier triangle decoder. Inputs s b t  number_of_quartets  number_of_higher_atoms, then their seven coefficients.
// Reconstructs e-pair counts by triangle parity and modulo 3 (one free global residue); no cut graph is read/generated.
#include <bits/stdc++.h>
using namespace std;int pc(int a){return __builtin_popcount(a);}int sig(int a,int b){return (pc(a&b)&1)?-1:1;}
int s,b,t,h,Hn,V[7],F[128],d[7],ps[7],ts[7],ss[7],ep[128],K[128],res[128],rone[128],ix[7][7];vector<int>E,U;long long nst=0,nden=0,nkc=0,nmod=0,npr=0,sol=0;
int md(int k,int q=3){return (k%q+q)%q;}
void check(){
 ++nst;
 for(int i=0;i<7;++i){ps[i]=ts[i]+ss[i]-d[i];if(ps[i]<0||ps[i]>b)return;}
 if(accumulate(ps,ps+7,0)!=2*b)return;
 ++nden;
 for(int u:U){int m=127^u,z=10+F[m]-b;for(int i=0;i<7;i++)if(u>>i&1)z+=2*ps[i];
  for(int i=0;i<7;i++)z-=ss[i]*sig(1<<i,m);for(int v:U)if(ep[v])z-=ep[v]*sig(v,m);
  if(z<0||z%4)return;K[u]=z/4;}
 ++nkc;
 int sum[7][7]={},x[7]={};for(int i=2;i<7;i++)for(int j=i+1;j<7;j++){
  int w=(1<<i)|(1<<j);sum[i][j]=sum[j][i]=md(2*(K[w|1]-K[w|2]+K[3|(1<<i)]+K[3|(1<<j)]));}
 x[2]=md(2*(sum[2][3]+sum[2][4]-sum[3][4]));for(int i=3;i<7;i++)x[i]=md(sum[2][i]-x[2]);
 rone[3]=0;for(int i=2;i<7;i++){rone[1|(1<<i)]=x[i];rone[2|(1<<i)]=md(K[3|(1<<i)]-x[i]);for(int j=i+1;j<7;j++){int w=(1<<i)|(1<<j);rone[w]=md(K[w|1]-x[i]-x[j]);}}
 for(int u:U){int w=0;for(int z=u;z;z&=z-1)w+=rone[u^(z&-z)];if(md(w-K[u]))return;}
 ++nmod;
 int parity[128];for(int e:E){int w=0;for(int i=0;i<7;i++)if(!(e>>i&1))w+=K[e|(1<<i)];for(int i=0;i<7;i++)if(e>>i&1)w-=ps[i];if(md(w))return;parity[e]=md(w/3,2);}
 for(int m=0;m<3;m++){array<int,7> left;copy(ps,ps+7,left.begin());int base=0;bool good=true;
  for(int e:E){int r=md(rone[e]+m);if(r%2!=parity[e])r+=3;res[e]=r;base+=r;for(int i=0;i<7;i++)if(e>>i&1)left[i]-=r;}
  if(base>b||(b-base)%6)continue;for(int i:left)if(i<0||i%6)good=false;
  if(!good)continue;++npr;
  auto assign=[&](auto&&self,int start,int remain)->void{if(remain==0){if(any_of(left.begin(),left.end(),[](int x){return x!=0;}))return;int low=0;
    for(int u:U){int z=K[u];for(int k=u;k;k&=k-1)z-=res[u^(k&-k)];if(z<0||z%6)return;low+=z/6;}
    if(low!=h)return;sol++;if(sol<=3){cout<<"survivor excess";for(int i=0;i<7;i++)if(ss[i])cout<<" "<<(1<<i)<<":"<<ss[i];for(int z:E)if(res[z])cout<<" "<<z<<":"<<res[z];for(int u:U)if(ep[u])cout<<" "<<u<<":"<<ep[u];cout<<endl;}return;}
    for(int j=start;j<E.size();j++){int e=E[j],a=__builtin_ctz(e),c=__builtin_ctz(e^(1<<a));if(left[a]<6||left[c]<6)continue;left[a]-=6;left[c]-=6;res[e]+=6;self(self,j,remain-1);res[e]-=6;left[a]+=6;left[c]+=6;}};
   assign(assign,0,(b-base)/6);
 }
}
int main(){cin>>s>>b>>t>>h>>Hn;for(int v=1;v<128;v++){if(pc(v)==2)E.push_back(v);if(pc(v)==3)U.push_back(v);}
 for(int k=0;k<Hn;k++){int a[7];for(int&i:a)cin>>i;for(int v=1;v<128;v++)if(pc(v)<=3){int w=0;for(int i=0;i<7;i++)if(v>>i&1)w+=a[i];if(w==1)for(int r=1;r<128;r++)if(pc(r)==4||pc(r)==6)F[r]+=sig(v,r);}}
 for(int i=0;i<7;i++){int a=10+F[127^(1<<i)]-b+s+t;if(a%2||abs(10+F[127^(1<<i)])>s+b+t){cout<<"sixth contradiction"<<endl;return 0;}d[i]=a/2;}
 auto tr=[&](auto&&self,int j,int r)->void{if(!r){check();return;}for(int k=j;k<U.size();k++){int u=U[k];for(int i=0;i<7;i++)if(u>>i&1)ts[i]++;ep[u]++;self(self,k,r-1);ep[u]--;for(int i=0;i<7;i++)if(u>>i&1)ts[i]--;}};
 auto sn=[&](auto&&self,int j,int r)->void{if(!r){tr(tr,0,t);return;}for(int k=j;k<7;k++){ss[k]++;self(self,k,r-1);ss[k]--;}};sn(sn,0,s);
 cout<<"all "<<nst<<" nonneg_degrees "<<nden<<" nonnegative_integral_K "<<nkc<<" triangle_mod_3 "<<nmod<<" CR_degrees "<<npr<<" complete "<<sol<<endl;
}
