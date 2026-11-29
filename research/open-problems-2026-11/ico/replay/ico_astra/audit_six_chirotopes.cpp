// Direct exhaustive superset over real rank-3 configurations of SIX simple projective points. No sample metric or moduli assumption.
// Fix independent 0,1,2, and reorient each remaining vector so first nonzero coordinate in its standard basis is positive.
#include <bits/stdc++.h>
using namespace std;using U=uint32_t;int sgn(long long x){return(x>0)-(x<0);}using Pt=array<int,3>;int det(Pt a,Pt b,Pt c){return sgn((long long)a[0]*(b[1]*c[2]-b[2]*c[1])+(long long)a[1]*(b[2]*c[0]-b[0]*c[2])+(long long)a[2]*(b[0]*c[1]-b[1]*c[0]));}
int q[6][6][6];vector<Pt>tri,coords;unordered_map<U,int>known;set<int>realized;long long total=0,accept=0,extra=0;U powers[20];
void put(int i,int j,int k,int v){q[i][j][k]=q[j][k][i]=q[k][i][j]=v;q[j][i][k]=q[i][k][j]=q[k][j][i]=-v;}
U key(){U v=0;for(int h=0;h<20;h++){auto [i,j,k]=tri[h];v+=U(q[i][j][k]+1)*powers[h];}return v;}
vector<int>signs(int a,int b){if(!a||!b||a!=b)return {sgn(a-b)};return {-1,0,1};}
void finish(){total++;
 // Alternating Plucker three-term expression sums to 0: its signs include both +/- or all vanish.
 for(int a=0;a<6;a++)for(int skip=0;skip<6;skip++)if(skip!=a){int v[4],n=0;for(int b=0;b<6;b++)if(b!=a&&b!=skip)v[n++]=b;int i=v[0],j=v[1],k=v[2],l=v[3];
 int x=q[a][i][j]*q[a][k][l],y=-q[a][i][k]*q[a][j][l],z=q[a][i][l]*q[a][j][k];if((x||y||z)&&!(min({x,y,z})<0&&max({x,y,z})>0))return;}
 vector<int>B;for(auto [i,j,k]:tri)if(q[i][j][k])B.push_back((1<<i)|(1<<j)|(1<<k));
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){bool ok=false;for(int k=0;k<6;k++)ok|=q[i][j][k]!=0;if(!ok)return;}
 bool bas[64]{};for(int b:B)bas[b]=true;for(int a:B)for(int b:B)for(int x=a&~b;x;x&=x-1){bool ok=false;for(int y=b&~a;y;y&=y-1)if(bas[(a^(x&-x))|(y&-y)]){ok=true;break;}if(!ok)return;}
 ++accept;U v=key();if(!known.count(v)){if(extra<5)cerr<<"extra GP+matroid code "<<v<<"\n";extra++;}else realized.insert(known.at(v));}
void rec(int h,vector<pair<Pt,vector<int>>>const&options){if(h==(int)options.size()){finish();return;}auto [ix,vals]=options[h];for(int a:vals){put(ix[0],ix[1],ix[2],a);rec(h+1,options);}}
int main(int ac,char**av){for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)tri.push_back({i,j,k});powers[0]=1;for(int i=1;i<20;i++)powers[i]=3u*powers[i-1];
 ifstream f(ac>1?av[1]:"/tmp/ico_sixclasses.dat");int id,z,g;U a,b;string tag;while(f>>id>>a>>b>>z>>g>>tag){array<Pt,6>P;for(auto&v:P)for(int&i:v)f>>i;int u;for(int i=0;i<g*12;i++)f>>u;
 array<int,6>p={0,1,2,3,4,5};do{int t[20];for(int h=0;h<20;h++){auto[i,j,k]=tri[h];t[h]=det(P[p[i]],P[p[j]],P[p[k]]);}for(unsigned m=0;m<64;m++){U v=0;for(int h=0;h<20;h++){auto [i,j,k]=tri[h];int s=__builtin_parity(m&((1u<<i)|(1u<<j)|(1u<<k)))?-t[h]:t[h];v+=U(s+1)*powers[h];}auto [it,ins]=known.emplace(v,id);assert(ins||it->second==id);}}while(next_permutation(p.begin(),p.end()));}
 for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){if((!!a+!!b+!!c)<2)continue;if((a?a:b?b:c)<0)continue;coords.push_back({a,b,c});}assert(coords.size()==10);put(0,1,2,1);
 for(auto x:coords)for(auto y:coords)for(auto z:coords){array<Pt,3>v={x,y,z};for(int h=0;h<3;h++){put(1,2,3+h,v[h][0]);put(0,2,3+h,-v[h][1]);put(0,1,3+h,v[h][2]);}vector<pair<Pt,vector<int>>>opts;
 for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int k=0;k<3;k++){int r=(k+1)%3,s=(k+2)%3;opts.push_back({{k,3+a,3+b},signs(v[a][r]*v[b][s],v[a][s]*v[b][r])});}opts.push_back({{3,4,5},{-1,0,1}});rec(0,opts);}
 cout<<"standard-frame candidate sign assignments "<<total<<", admitted by real necessary identities "<<accept<<", lying outside stored coordinate catalogues "<<extra<<", distinct represented classes "<<realized.size()<<", total labelled+signed encodings represented "<<known.size()<<"\n";assert(extra==0&&realized.size()==17);cout<<"PASS all simple real six-point projective-plane vector sign configurations are covered; no projective-metric equality assumed.\n";}
