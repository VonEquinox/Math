// Every actual metric chart of the 9-direction disjoint-rich-line class is represented; necessary geometric/circuit/Hall tests never posit a symmetric factorization. Branches with no proof remain OPEN.
#include<bits/stdc++.h>
using namespace std;using M=array<array<int,9>,9>;using T=array<M,9>;using Mask=unsigned;int pc(int n){return __builtin_popcount(n);}int bit(int n){return __builtin_ctz(n);}
struct Dec{int z,h;array<int,18>m;};map<pair<int,int>,vector<Dec>>db;
int sign0(int a){return (a>0)-(a<0);}int cp(int p,int q){if(p>q)swap(p,q);int t=p+q,r=min(p*q,min(30,t+11));if(t<=8)r=min(r,t*t/4);if(t<=13)r=min(r,2*t);if(t<=16)r=min(r,26);if(t<=11)r=min(r,21);if(p==2)r=min(r,max(min(2*q,26),min(q,30)));if(p==3){int s[14]={0,3,6,9,12,14,16,17,18,20,22,24,24,26};r=min(r,q<=13?s[q]:q<=20?26:q<=27?27:min(q,30));}static vector<vector<pair<int,int>>>F={{{1,26},{2,13},{4,12},{5,8}},{{1,27},{3,21},{4,13},{7,10},{8,9}},{{1,28},{4,20},{6,14},{7,11},{8,10},{9,9}},{{1,29},{9,10}},{{1,30},{10,10}}};for(int c=0;c<5;c++){bool h=false;for(auto[x,y]:F[c])h|=p>=x&&q>=y;if(!h)r=min(r,25+c);}return r;}
int width(int a,int b,int z0,const T&q,const Dec&d,const vector<M>&axes,vector<int>&C){int g[11],sg[11],n=0;for(int j=0;j<d.z;j++)g[n]=-1,sg[n++]=0;for(int j=0;j<18;j++)for(int k=0;k<d.m[j];k++)g[n]=j/2,sg[n++]=1-2*(j%2);assert(n==11);auto det=[&](int i,int j,int k){return g[i]<0||g[j]<0||g[k]<0?0:q[g[i]][g[j]][g[k]]*sg[i]*sg[j]*sg[k];};
 for(int u=0;u<9;u++)for(int v=0;v<u;v++){int p=0,m=0;for(int i=0;i<11;i++)if(g[i]>=0){int t=q[u][v][g[i]]*sg[i];p+=t>0;m+=t<0;}if(11-p-m+p*m<12)return 0;}
 for(int i=0;i<11;i++){if(g[i]<0){C.push_back(1<<i);continue;}for(int j=0;j<i;j++)if(g[j]>=0){int ij=(1<<i)|(1<<j);if(g[i]==g[j]){if(sg[i]!=sg[j])C.push_back(ij);continue;}for(int k=0;k<j;k++)if(g[k]>=0&&g[k]!=g[i]&&g[k]!=g[j]){int ijk=ij|(1<<k);int v=det(i,j,k);if(!v){int t=0;while(!det(i,j,t))t++;if(det(j,k,t)==det(i,j,t)&&det(k,i,t)==det(i,j,t))C.push_back(ijk);continue;}for(int l=0;l<k;l++)if(g[l]>=0&&det(k,j,l)==v&&det(i,k,l)==v&&det(j,i,l)==v)C.push_back(ijk|(1<<l));}}}
 int h=0;for(auto v:C)h+=pc(v)<=3;assert(h==d.h&&h>=10);if(C.size()<30)return 1;sort(C.begin(),C.end());for(int i=0;i<11;i++)for(int j=0;j<i;j++){int f=(1<<i)|(1<<j),m=0;for(int v:C)m+=bool(v&f);if(m<4)return 2;}
 for(auto&D:axes){int t[11][11]{},z[3]{},zero[11]{};vector<pair<int,int>>A;for(int i=0;i<11;i++)for(int j=0;j<11;j++)if(g[i]>=0&&g[j]>=0)t[i][j]=D[g[i]][g[j]]*sg[i]*sg[j];
 for(int i=0;i<11;i++){zero[i]=all_of(t[i],t[i]+11,[](int x){return !x;});if(zero[i]){int side=0;if(g[i]>=0){for(int x=0;x<9&&!side;x++)for(int y=0;y<9&&!side;y++)if(D[x][y])side=D[x][y]*q[g[i]][x][y]*sg[i];assert(side);}A.emplace_back(1<<i,side);z[1+side]++;}}
 for(int i=0;i<11;i++)if(!zero[i])for(int j=0;j<i;j++)if(!zero[j]&&!t[i][j]){int k=0;while(!t[i][k])k++;if(t[j][k]==-t[i][k]){int side=det(i,j,k)*t[j][k];A.emplace_back((1<<i)|(1<<j),side);z[1+side]++;}}
 for(int i=0;i<11;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)if(t[i][j]&&t[i][j]==t[j][k]&&t[i][j]==t[k][i]){int side=det(i,j,k)*t[j][k];A.emplace_back((1<<i)|(1<<j)|(1<<k),side);z[1+side]++;}
 if(A.size()<19||30-z[1]>cp(z[0],z[2]))return 3;if(A.size()==19&&z[1]>=8)return 3;
 int fa[64];assert(A.size()<64);iota(fa,fa+64,0);auto root=[&](int i){while(fa[i]!=i)i=fa[i]=fa[fa[i]];return i;};vector<pair<int,int>>E;for(int v:C){int u=-1,w=-1,n=0;for(int j=0;j<A.size();j++)if(!(A[j].first&~v)){if(n++==0)u=j;else w=j;}assert(n==1&&A[u].first==v&&A[u].second==0||n==2&&(A[u].first|A[w].first)==v&&A[u].second*A[w].second==-1);if(n==1)w=u;fa[root(u)]=root(w);E.emplace_back(u,w);}
 int ec[64]{},vc[64]{};for(auto[u,w]:E)ec[root(u)]++;for(int i=0;i<A.size();i++)vc[root(i)]++;int rank=0;for(int i=0;i<A.size();i++)rank+=min(ec[i],vc[i]);if(rank<19)return 4;
 }return 5;}

vector<Dec>ds;int m[18];void gen(int i,int s,int z){if(i==9){if(s)return;
 for(int j=0;j<9;j++)if(m[2*j]!=m[2*j+1]){if(m[2*j]<m[2*j+1])return;break;}Dec d{};d.z=z;d.h=z;for(int i=0;i<18;i++)d.m[i]=m[i];for(int j=0;j<9;j++)d.h+=m[2*j]*m[2*j+1];ds.push_back(d);return;}
 for(int n=1;n<=s-(8-i);n++)for(int u=0;u<=n;u++){m[2*i]=u;m[2*i+1]=n-u;gen(i+1,s-n,z);}}
int main(int ac,char**av){assert(ac==5);int shard=atoi(av[3]),shards=atoi(av[4]);ifstream ch(av[1]);ofstream fo(av[2]);gen(0,10,1);assert(ds.size()==3456);vector<unsigned char>B;for(auto&d:ds)B.push_back(d.h);
 vector<vector<unsigned char>>L;vector<array<int,3>>T3;for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int k=j+1;k<9;k++){T3.push_back({i,j,k});for(int u:{0,1})for(int v:{0,1}){vector<unsigned char>z;for(auto&d:ds){auto&m=d.m;z.push_back(m[2*i]*m[2*j+u]*m[2*k+v]+m[2*i+1]*m[2*j+(u^1)]*m[2*k+(v^1)]);}L.push_back(move(z));}}
 
 map<int,vector<uint64_t>>plane;int words=(ds.size()+63)/64;
 auto planehash=[&](const array<int,9>& v)->int{int h=0;for(int s:v)h=3*h+1+s;return min(h,19682-h);};
 auto fetch=[&](const array<int,9>&v){int h=planehash(v);auto [it,n]=plane.try_emplace(h);if(n){auto&m=it->second;m.assign(words,0);for(int j=0;j<ds.size();j++){int p=0,q=0;for(int i=0;i<9;i++)if(v[i]){p+=ds[j].m[2*i+(v[i]<0)];q+=ds[j].m[2*i+(v[i]>0)];}if(11-p-q+p*q>=12)m[j>>6]|=1ull<<(j&63);}}return &it->second;};
 int ci,old,nz,rich,nch=0;long long cnt=0;map<int,long long>stats,HS,NS;while(ch>>ci>>old>>nz>>rich){assert(ci==nch++);T q{};for(auto[i,j,k]:T3){int v;ch>>v;q[i][j][k]=q[j][k][i]=q[k][i][j]=v;q[j][i][k]=q[k][j][i]=q[i][k][j]=-v;}
 if(ci%shards!=shard)continue;vector<int>terms;set<int>flat;for(int t=0;t<84;t++){auto[i,j,k]=T3[t];if(q[i][j][k])continue;int p=0;while(!q[i][j][p])p++;int x=q[j][k][p],y=q[k][i][p],z=q[i][j][p];terms.push_back(4*t+2*(x!=y)+(x!=z));}
 auto sig=B;for(int t:terms)for(int i=0;i<(int)ds.size();i++)sig[i]+=L[t][i];
 vector<uint64_t>fit(words,~0ull);for(int x=0;x<9;x++)for(int y=0;y<x;y++){auto p=fetch(q[x][y]);for(int w=0;w<words;w++)fit[w]&=(*p)[w];}
 vector<int>live;for(int j=0;j<ds.size();j++){cnt++;if(sig[j]<10)stats[-1]++;else if((fit[j>>6]>>(j&63))&1)live.push_back(j);else stats[0]++;}if(live.empty())continue;
 vector<M>A;set<M>X;auto save=[&](M a){auto b=a;for(auto&r:b)for(int&x:r)x=-x;X.insert(min(a,b));};
 for(int i=0;i<9;i++){save(q[i]);for(int j=0;j<9;j++)if(i!=j)for(int s:{-1,1}){M a{};for(int b=0;b<9;b++)for(int c=0;c<9;c++)a[b][c]=sign0(2*q[i][b][c]+s*q[j][b][c]);save(a);}}A.assign(X.begin(),X.end());
 int fr=0;for(int di:live){int h=sig[di];assert(h>=10);Dec d=ds[di];d.h=h;vector<int>C;int r=width(0,0,0,q,d,A,C);stats[r]++;if(r!=5)continue;HS[h]++;NS[C.size()]++;fr++;fo<<ci<<" "<<di<<" "<<d.z<<" ";for(int x:d.m)fo<<char('a'+x);fo<<" "<<C.size()<<" "<<d.h;for(int u:C)fo<<" "<<u;fo<<"\n";}if(nch%5000<shards)cout<<"chart "<<nch<<" survivors "<<stats[5]<<endl;}
 cout<<"PASS all remaining actual zero-slot nine-direction intersecting native sign charts "<<nch<<" choices/z/signed slots "<<ds.size()<<" after global sign; candidates "<<cnt<<" status";for(auto[k,v]:stats)cout<<" "<<k<<":"<<v;cout<<" left by short";for(auto[k,v]:HS)cout<<" "<<k<<":"<<v;cout<<" and by size";for(auto[k,v]:NS)cout<<" "<<k<<":"<<v;cout<<endl;}
