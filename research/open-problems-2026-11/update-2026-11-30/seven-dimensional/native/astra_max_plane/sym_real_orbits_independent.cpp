// C++17. Independent native block-count replay in deficit coordinates. No Python arrangement / line pairing used.
#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <cassert>
using namespace std;
using V=array<long long,3>;using H=array<long long,4>;
long long cn(int n,int k){if(k<0||k>n)return 0;long long a=1;for(int j=1;j<=min(k,n-k);j++)a=a*(n-j+1)/j;return a;}
long long det(V a,V b,V c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
struct Row {V z;int l;long long h;};
long long go(int n){const long long T=1000003;long long count=0,bad=0,patterns=0;
for(int r=2;r<=3;r++)for(int a=n-1;a>=1;a--)for(int b=a;b>=1;b--){
int c=n-a-b;if(r==2&&c!=0)continue;if(r==3&&(c<1||c>b))continue; V m={a,b,c};
long long orb=cn(n,a)*cn(n-a,b);if(orb>=1LL*n*(n-1)*(n-1)/2)continue;patterns++;
vector<Row> rows;for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)for(int k=0;k<=c;k++){int s=i+j+k;if(!s||s>n/2)continue;rows.push_back({V{i,j,k},s,cn(a,i)*cn(b,j)*cn(c,k)});}
set<H> candidates;auto add=[&](V v,long long den){if(!den)return;if(den<0){den=-den;for(auto &z:v)z=-z;}long long gc=den;for(auto z:v)gc=gcd(gc,abs(z));candidates.insert({v[0]/gc,v[1]/gc,v[2]/gc,den/gc});};
if(r==2){
 add({T*b,n-2-a*T,0},b);for(auto e:rows){auto z=e.z;long long d=a*z[1]-b*z[0];add({(n-2)*z[1]-b*(e.l-1),a*(e.l-1)-(n-2)*z[0],0},d);}
}else{
 add({c*T,c*T*T,n-2-a*T-b*T*T},c);
 auto solve=[&](V v,long long h,V w,long long g){long long d=det(m,v,w);if(!d)return;V a1=cross(v,w),a2=cross(w,m),a3=cross(m,v),ans;for(int i=0;i<3;i++)ans[i]=(n-2)*a1[i]+h*a2[i]+g*a3[i];add(ans,d);};
 for(auto e:rows)for(int j=0;j<3;j++){V unit={0,0,0};unit[j]=1;solve(e.z,e.l-1,unit,T);}
 for(int i=0;i<(int)rows.size();i++)for(int j=0;j<i;j++)solve(rows[i].z,rows[i].l-1,rows[j].z,rows[j].l-1);
}
for(auto v:candidates){bool dup=false,unit=true;for(int i=0;i<r;i++){unit&=v[i]>=0&&v[i]%v[3]==0;for(int j=0;j<i;j++)dup|=v[i]==v[j];}if(dup||unit)continue;count++;
 vector<long long> h(n+1);for(auto e:rows)if(inner_product(v.begin(),v.begin()+3,e.z.begin(),0LL)==(e.l-1)*v[3])h[e.l]+=e.h;
 long long price=0;for(int s=1;s<=n/2;s++){__int128 Z=(__int128)h[s]*orb;assert(Z%cn(n,s)==0);Z/=cn(n,s);int den=s*(n-s);price+=(s*2==n?n/2:n)*(long long)((Z+den-1)/den);}if(price>orb){bad++;cerr<<"invalid orbit N "<<n<<" cost "<<orb<<" rounded "<<price<<"\n";}
}}
cout<<"N="<<n<<" small patterns="<<patterns<<" explicit rational normals="<<count<<" failed="<<bad<<"\n";return bad;
}
int main(){long long b=0;for(int n=3;n<=41;n++)b+=go(n);return b!=0;}
