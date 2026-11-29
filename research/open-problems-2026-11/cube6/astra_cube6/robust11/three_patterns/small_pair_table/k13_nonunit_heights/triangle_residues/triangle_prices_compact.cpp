// Enumerate triangle valuations of actual edge colourings over F3. Full Sn orbit insertion only, no hypothetical symmetry of any solution. Retain only mass <= cap.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_set>
#include <vector>
using U=uint64_t;using earr=std::array<int,21>;using tarr=std::array<int,35>;
struct Elem{earr w; tarr q; int sum;};using perm=std::array<unsigned char,35>;int N=7, k=1,cap=10,edges[8],tri[8],ei[7][7],ti[7][7][7],T[35][3],E[21][2];U pow3[36];std::vector<perm> G[8];std::unordered_set<U> visited[8];long long count[8][30]{}, labelled[8][30]{}; static unsigned char bits6[597873];
void init(){int e=0,t=0;for(int j=0;j<7;j++){for(int i=0;i<j;i++){ei[i][j]=ei[j][i]=e;E[e][0]=i;E[e][1]=j;e++;for(int h=0;h<i;h++){int a[3]={h,i,j};std::copy(a,a+3,T[t]);do{ti[a[0]][a[1]][a[2]]=t;}while(std::next_permutation(a,a+3));t++;}}edges[j+1]=e;tri[j+1]=t;}pow3[0]=1;for(int i=1;i<36;i++)pow3[i]=3*pow3[i-1];for(int n=4;n<=7;n++){int a[7]={0,1,2,3,4,5,6};do{perm z{};for(int j=0;j<tri[n];j++)z[j]=ti[a[T[j][0]]][a[T[j][1]]][a[T[j][2]]];G[n].push_back(z);}while(std::next_permutation(a,a+n));}}
void ext(Elem const&v,int n);void admit(Elem const&v,int n){if(v.sum>cap)return;U code=0;for(int i=0;i<tri[n];i++)code+=pow3[i]*v.q[i];size_t orb=0;if(n<7){
 // Dense rank of a true normalized F3 edge colouring: first pair set to 0. For six tags 3^14 bits, not one word per orbit image.
 auto edgecode=[&](int const*P){int x=0,t=1,shift=v.w[ei[P[0]][P[1]]];for(int e=1;e<edges[n];e++){x+=t*((v.w[ei[P[E[e][0]]][P[E[e][1]]]]-shift+3)%3);t*=3;}return x;};
 if(n==5){if(visited[n].count(code))return;size_t m=visited[n].size();for(auto const &z:G[n]){U c=0;for(int j=0;j<tri[n];j++)c+=pow3[z[j]]*v.q[j];visited[n].insert(c);}orb=visited[n].size()-m;}
 else {int a[7]={0,1,2,3,4,5,6};int l=edgecode(a);if(bits6[l/8]>>(l%8)&1)return;do{int v=edgecode(a);if(!(bits6[v/8]>>(v%8)&1)){bits6[v/8]|=1<<(v%8);orb++;}}while(std::next_permutation(a,a+n));}
}else{
 // Values of all pair link histograms canonically color the seven degree positions. Sort by this invariant; within equal-color blocks exhaust all label permutations, and count exact automorphisms.
 using Sig=std::array<int,6>;std::array<Sig,7>V;int a[7]={0,1,2,3,4,5,6};for(int i=0;i<7;i++){int o=0;for(int j=0;j<7;j++)if(j!=i){int x=0,y=0;for(int z=0;z<7;z++)if(z!=i&&z!=j){int b=v.q[ti[i][j][z]];x+=b==1;y+=b==2;}V[i][o++]=x+6*y;}std::sort(V[i].begin(),V[i].end());}std::sort(a,a+7,[&](int i,int j){return V[i]!=V[j]?V[i]<V[j]:i<j;});U minc=~U(0);int num=0;
 auto all=[&](auto&&self,int st)->void{if(st==7){U c=0;for(int j=0;j<35;j++)c+=pow3[j]*v.q[ti[a[T[j][0]]][a[T[j][1]]][a[T[j][2]]]];if(c<minc){minc=c;num=1;}else if(c==minc)num++;return;}int e=st+1;while(e<7&&V[a[st]]==V[a[e]])e++;do{self(self,e);}while(std::next_permutation(a+st,a+e));};
 all(all,0);if(!visited[7].insert(minc).second)return;assert(num>0&&5040%num==0);orb=5040/num;
}assert(orb>0&&G[n].size()%orb==0);count[n][v.sum]++;labelled[n][v.sum]+=orb;if(n==7){std::cout<<"leaf "<<v.sum<<" orbit "<<orb<<" signal";for(int i=0;i<35;i++)if(v.q[i])std::cout<<' '<<(T[i][0]*100+T[i][1]*10+T[i][2])<<':'<<v.q[i];std::cout<<'\n';}else ext(v,n);}
void ext(Elem const&v,int n){for(int z=0;z<(int)pow3[n];z++){Elem u=v;int x=z,i=0;for(;i<n;i++){int y=x%3;x/=3;u.w[ei[i][n]]=y;for(int j=0;j<i;j++){int c=(3+u.w[ei[j][n]]+y+u.w[ei[j][i]]-k)%3;u.q[ti[j][i][n]]=c;u.sum+=c;}if(u.sum>cap)break;}if(i==n)admit(u,n+1);}}
int main(int ac,char**av){assert(ac==3);k=atoi(av[1]);cap=atoi(av[2]);assert(0<=k&&k<=2&&0<=cap&&cap<29);init(); // start at five vertices: from four triangle residues, edge coloring is NOT unique modulo global colour shift, so do not quotient at n=4.
for(int z=0;z<(int)pow3[edges[5]];z++){Elem v{};int x=z;for(int i=0;i<edges[5];i++){v.w[i]=x%3;x/=3;}if(v.w[0])continue;for(int j=0;j<tri[5];j++){int a=T[j][0],b=T[j][1],c=T[j][2];v.q[j]=(3+v.w[ei[a][b]]+v.w[ei[a][c]]+v.w[ei[b][c]]-k)%3;v.sum+=v.q[j];}admit(v,5);}
for(int n=5;n<=7;n++){std::cout<<"SUMMARY "<<n<<" k "<<k<<" cap "<<cap<<" shape:labelled by residue-weight";for(int j=0;j<=cap;j++)if(count[n][j])std::cout<<' '<<j<<'='<<count[n][j]<<':'<<labelled[n][j];std::cout<<'\n';}return 0;}
