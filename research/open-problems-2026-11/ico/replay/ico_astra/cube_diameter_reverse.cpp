// Independent direction-first enumeration: start at an EXTERIOR center on a genuine antipodal chord, choose four other incident chords, arrange as cube fibers. Reconcile complete physical ten-sets with corner-first list.
#include <bits/stdc++.h>
using namespace std;using U=uint32_t;int meet[435][435],edge[30][30],opp[30];array<int,2>epts[435];set<U>plane4,all;
bool cop(int a,int b,int c,int d){U w=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);return __builtin_popcount(w)==4&&plane4.count(w);}
bool penc(int a,int b,int c,int d){int k=meet[a][b];return k<0&&meet[a][c]==k&&meet[a][d]==k&&meet[b][c]==k&&meet[b][d]==k&&meet[c][d]==k;}
int main(int ac,char**av){assert(ac==3);int ep=0;for(int i=0;i<30;i++)for(int j=i+1;j<30;j++){epts[ep]={i,j};edge[i][j]=edge[j][i]=ep++;}ifstream f("/tmp/ico_chords30.dat");int n,m,N;f>>n>>m>>N;assert(n==30&&m==435);map<int,set<int>>pts;while(N--){int a,b,k;f>>a>>b>>k;meet[a][b]=meet[b][a]=k;if(k<0){pts[k].insert(a);pts[k].insert(b);}}assert(f);ifstream g("/tmp/ico_grid.dat");g>>N;while(N--){int a,b,c,d;g>>a>>b>>c>>d;plane4.insert((1u<<a)|(1u<<b)|(1u<<c)|(1u<<d));}ifstream op(av[1]);for(int&i:opp)op>>i;assert(op);long long pencils=0,quads=0,found=0;
 for(auto&[key,ls]:pts)if(ls.size()>=5){for(int axis:ls){auto[lo,hi]=epts[axis];if(opp[lo]!=hi)continue;pencils++;vector<int>y;for(int a:ls)if(a!=axis)y.push_back(a);for(int u=0;u<(int)y.size();u++)for(int v=u+1;v<(int)y.size();v++)for(int t=v+1;t<(int)y.size();t++)for(int z=t+1;z<(int)y.size();z++){array<int,4>a={y[u],y[v],y[t],y[z]};quads++;bool ok=false;array<int,3>perm={1,2,3};
 do{int p[4]={a[0],a[perm[0]],a[perm[1]],a[perm[2]]};for(int s=0;s<8;s++){int h[4][2];for(int i=0;i<4;i++){int w=i?(s>>(i-1)&1):0;h[i][0]=epts[p[i]][w];h[i][1]=epts[p[i]][w^1];}
 if(cop(h[0][0],h[0][1],h[1][0],h[2][0]))continue;
 if(!cop(h[0][0],h[1][0],h[2][0],h[3][0])||!cop(h[0][1],h[1][1],h[2][1],h[3][1]))continue;
 bool all4=true;for(auto ij:vector<pair<int,int>>{{0,1},{0,2},{1,3},{2,3}}){auto[i,j]=ij;all4&=cop(h[i][0],h[i][1],h[j][0],h[j][1]);}if(!all4)continue;
 bool axb=penc(edge[h[0][0]][h[1][0]],edge[h[0][1]][h[1][1]],edge[h[2][0]][h[3][0]],edge[h[2][1]][h[3][1]]);
 bool axc=penc(edge[h[0][0]][h[2][0]],edge[h[0][1]][h[2][1]],edge[h[1][0]][h[3][0]],edge[h[1][1]][h[3][1]]);if(axb&&axc){ok=true;break;}}
 if(ok)break;}while(next_permutation(perm.begin(),perm.end()));if(ok){U w=(1u<<lo)|(1u<<hi);for(int j:a){w|=(1u<<epts[j][0])|(1u<<epts[j][1]);}assert(__builtin_popcount(w)==10);all.insert(w);found++;}}}}
 ifstream exp(av[2]);string l;set<U>E;while(getline(exp,l)){U z=0;istringstream s(l);int i;while(s>>i)z|=1u<<i;assert(__builtin_popcount(z)==10&&E.insert(z).second);}assert(E==all&&all.size()==225);cout<<"PASS independent diameter-first pencils "<<pencils<<", quartets tested "<<quads<<", consistent anchored configurations "<<found<<"; exactly the same 225 physical ten-sets as the independent corner-first computation."<<endl;}
