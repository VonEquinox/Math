/* Direct F_251 original-coordinate Hasse jet row ranks. No normal-form
construction, symmetry, or assumptions about the unseen polynomial. */
#include <bits/stdc++.h>
using namespace std;using I=vector<int>;using VI=vector<I>;using U=uint16_t;const int p=251;
VI vec(int d,int k,int exact=0){VI v;I cur(d);function<void(int,int)>rec=[&](int j,int r){if(j==d){if(!exact||!r)v.push_back(cur);return;}for(int l=0;l<=r;l++){cur[j]=l;rec(j+1,r-l);}};rec(0,k);return v;}
int choose(int n,int k){if(k>n)return 0;long long v=1;for(int i=1;i<=k;i++)v=v*(n-i+1)/i;return v%p;}
struct Mat{int n,r=0,inv[p];vector<vector<U>> piv;Mat(int n):n(n),piv(n){inv[1]=1;for(int i=2;i<p;i++)inv[i]=(p-p/i*inv[p%i]%p)%p;}
bool add(vector<U>&a){for(int j=0;j<n;++j){if(!a[j])continue;if(piv[j].empty()){int x=inv[a[j]];for(int v=j;v<n;v++)a[v]=(int(a[v])*x)%p;piv[j]=a;r++;return true;}int x=p-a[j];auto&b=piv[j];for(int v=j;v<n;v++)a[v]=(int(a[v])+x*b[v])%p;}return false;}};
void dimension(VI axes,int k,int ell){int d=axes.size();VI red;I cur(d);function<void(int)>r=[&](int i){if(i==d){if(cur!=I(d))red.push_back(cur);return;}for(auto s:axes[i]){cur[i]=s;r(i+1);}};r(0);
int N=axes[0].size()-1,D=d*N+(N+1)*(k-1)-2;
 auto X=vec(d,D);auto parts=vec(d,k-1);Mat mat(X.size());auto add=[&](I x,I a){vector<U>row(X.size());int f[8][32]={};for(int i=0;i<d;i++){int z=1;for(int v=a[i];v<=D;v++){f[i][v]=z*choose(v,a[i])%p;z=z*x[i]%p;}}for(int j=0;j<int(X.size());j++){int t=1;for(int i=0;i<d;i++)t=t*f[i][X[j][i]]%p;row[j]=t;}return mat.add(row);};
 for(auto x:red)for(auto a:parts)add(x,a);
 if(ell)for(auto a:vec(d,ell-1))add(I(d),a);

 int rr=mat.r;for(auto a:parts)if(accumulate(a.begin(),a.end(),0)>=ell)add(I(d),a);int dim=mat.r-rr,q=k-2;
 int expected=q<d?0:max(0,choose(q,d)-choose(ell+d-1,d));cout<<"d,n,k,l,D="<<d<<","<<N+1<<","<<k<<","<<ell<<","<<D<<" original white image dim="<<dim<<" predicted="<<expected<<"\n"<<flush;if(dim!=expected)exit(2);
}
int main(){for(int N: {1,2}){VI a(2,N==1?I{0,2}:I{0,1,3});for(int k=3;k<=7;k++)for(int l=0;l<=2;l++)dimension(a,k,l);}for(int k=4;k<=7;k++)for(int l=0;l<=2;l++)dimension({{0,1},{0,2},{0,3}},k,l);cout<<"PASS all original Hasse response dimensions.\n";}
