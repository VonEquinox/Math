// Independent complete enumerator: fixes the noncut multiset, then all realizations
// of its residual 5-vertex CUT DEGREE sequence. Does not use the inverse formulas
// for incoming directed degrees, pair excesses, or field arithmetic in four_optimal.
#include <bits/stdc++.h>
using namespace std;using Row=array<unsigned char,65>;int pc(int i){return __builtin_popcount(i);}vector<int>mask,X,Y,Z,H;int ei[5][5];vector<pair<int,int>>E;set<Row>out;Row row{};array<int,15>hits{};long long nons=0,dfs=0;bool needCompare=true;
void add(int id,int f){row[id]+=f;for(int i=0;i<15;i++)if(mask[id]>>i&1)hits[i]+=f;}
void cuts(int z){nons++;int sum=accumulate(hits.begin(),hits.begin()+5,0)+2*z-35;if(sum<0||sum>1)return;int first=sum?0:5,last=sum?4:5;for(int extra=first;extra<=last;extra++){array<int,5>d;for(int i=0;i<5;i++)d[i]=7+(extra==i)-hits[i];if(*min_element(d.begin(),d.end())<0||accumulate(d.begin(),d.end(),0)!=2*z)continue;array<int,10>up;bool ok=1;for(int i=0;i<10;i++){auto[a,b]=E[i];int num=hits[5+i]+d[a]+d[b]-7;if(num<0){ok=0;break;}up[i]=min({num/2,d[a],d[b]});}if(!ok)continue;
 auto grow=[&](auto&&fn,int j)->void{dfs++;for(int l=0;l<5;l++){int capacity=0;for(int k=j;k<10;k++){auto[a,b]=E[k];if(a!=l&&b!=l)continue;int f=a==l?b:a;capacity+=min(up[k],d[f]);}if(d[l]>capacity)return;}
  if(j==10){for(int k=0;k<15;k++){int got=0;for(int i=0;i<65;i++)if(mask[i]>>k&1)got+=row[i];assert(got>=7);}assert(out.insert(row).second);return;}
  auto[a,b]=E[j];int id=Z[j];for(int n=0;n<=up[j]&&n<=d[a]&&n<=d[b];n++){row[id]=n;d[a]-=n;d[b]-=n;fn(fn,j+1);d[a]+=n;d[b]+=n;}row[id]=0;};grow(grow,0);}}
void nonmult(const vector<int>&grp,int j,int cnt,function<void()>finish){if(!cnt){finish();return;}for(int i=j;i<grp.size();i++){add(grp[i],1);nonmult(grp,i,cnt-1,finish);add(grp[i],-1);}}
int main(int ac,char**av){ifstream fs(av[1]);int nn,count;fs>>nn>>count;assert(nn==65);mask.resize(nn);for(int&i:mask)fs>>i;vector<Row>ref;for(int i=0;i<count;i++){Row a{};int j,k;while(fs>>j&&j>=0){fs>>k;a[j]=k;}ref.push_back(a);}for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)ei[i][j]=ei[j][i]=E.size(),E.push_back({i,j});Z.assign(10,-1);
 // The independent geometrical catalogue from direct point enumeration must match.
 ifstream gg(av[2]);set<int>geom;int q;while(gg>>q)geom.insert(q);assert(geom.size()==95);set<int>eligible;for(int m:geom)if(3*pc(m&31)+pc(m>>5)>=7)eligible.insert(m);assert(eligible==set<int>(mask.begin(),mask.end()));
 for(int j=0;j<65;j++){int m=mask[j],a=pc(m&31),b=pc(m>>5);if(a==4&&b==0)X.push_back(j);else if(a==3&&b==3)Y.push_back(j);else if(a==2&&b==2)H.push_back(j);else if(a==2&&b==6){int x=__builtin_ctz(m&31),y=__builtin_ctz((m&31)&(m-1));Z[ei[x][y]]=j;}else assert(false);}assert(X.size()==5&&Y.size()==20&&H.size()==30&&*min_element(Z.begin(),Z.end())>=0);
 vector<int>an={-1};an.insert(an.end(),H.begin(),H.end());for(int j:an){int n=j>=0;if(n)add(j,1);for(int x=0;x<=15-n;x++)for(int y=0;x+y<=15-n;y++){int z=15-n-x-y,l1=4*x+3*y+2*z+2*n,l2=3*y+6*z+2*n;if(l1<35||l2<70)continue;
  nonmult(X,0,x,[&]{nonmult(Y,0,y,[&]{cuts(z);});});}if(n)add(j,-1);}
 set<Row>M(ref.begin(),ref.end());assert(M.size()==ref.size()&&M==out);cout<<"PASS separate noncut-multiset plus 5-vertex residual multigraph exact enumeration: "<<out.size()<<" matching arrangements; tested "<<nons<<" noncut multisets; degree-tree nodes "<<dfs<<endl;}
