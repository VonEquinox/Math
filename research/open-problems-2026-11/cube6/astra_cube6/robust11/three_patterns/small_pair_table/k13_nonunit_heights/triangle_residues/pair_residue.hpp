// Normalized ternary price edge colouring and physical pair hyperplane layer are jointly required.
// Irreducible marked-pair lemma: X + lambda = p + (h-k) e_q + sum(known pair corrections)
//                                    + undirected41Edges + star(41-tail counts), in F3.
#include <unordered_map>
namespace PJoint{
static constexpr unsigned ALL=(1u<<21)-1;
struct C3{unsigned x=0,y=0;};
inline C3 plus(C3 a,C3 b){const unsigned zeroa=ALL^(a.x|a.y),zerob=ALL^(b.x|b.y);return {(zeroa&b.x)|(a.x&zerob)|(a.y&b.y),(zeroa&b.y)|(a.x&b.x)|(a.y&zerob)};}
C3 row[462],starm[7][17],price;int ai[21][35];long long visits=0,pass=0;bool zready=false;I35 last{};
void prep(){int a[35][56]={};for(int t=0;t<35;t++){for(int e:te[t])a[t][e]=1;a[t][21+t]=1;}int piv=0;for(int e=1;e<21;e++){int j=piv;while(j<35&&!a[j][e])j++;assert(j<35);for(int d=0;d<56;d++)swap(a[piv][d],a[j][d]);int h=a[piv][e];for(int d=0;d<56;d++)a[piv][d]=a[piv][d]*h%3;for(int j=0;j<35;j++)if(j!=piv&&a[j][e]){h=a[j][e];for(int d=0;d<56;d++)a[j][d]=(a[j][d]+6-h*a[piv][d])%3;}for(int d=0;d<35;d++)ai[e][d]=a[piv][d+21];piv++;}for(int e=1;e<21;e++)for(int d=0;d<35;d++)ai[e][d]=a[e-1][d+21];assert(piv==20);
 for(int i=0;i<7;i++)for(int h=0;h<=16;h++)for(int e=0;e<21;e++)if((edgeP[e][0]==i||edgeP[e][1]==i)&&h%3){if(h%3==1)starm[i][h].y|=1u<<e;else starm[i][h].x|=1u<<e;}
 // Derive pair-correction feature generically from true residues. Verify at ALL 462 x 35 triangles.
 for(int r=0;r<462;r++){auto&H=rr[r];int real[21];for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];auto xi=[&](int a){return ((a%3+3)%3)==1;};auto c=H.c;
 int v=xi(c[i]+c[j])-H.P[e]+xi(c[i])-H.S[i]+xi(c[j])-H.S[j];if(H.type==0)v-=2*((c[i]==-4)+(c[j]==-4));if(H.type==1)v-=((c[i]==-3&&c[j]==0)||(c[j]==-3&&c[i]==0));if(H.type==2)v-=c[i]<0&&c[j]<0;real[e]=(v%3+3)%3;if(real[e]==1)row[r].y|=1u<<e;else if(real[e]==2)row[r].x|=1u<<e;}
 for(int t=0;t<35;t++){int v=0;for(int e:te[t]){int i=edgeP[e][0],j=edgeP[e][1];v+=real[e]+H.P[e]+H.S[i]+H.S[j];}int defect=(H.type==3||H.type==4)&&all_of(tc[t],tc[t]+3,[&](int i){return H.c[i]<=0;});assert((v-H.T[t]-defect)%3==0);}if(H.type==5||H.type==6)assert(!row[r].x&&!row[r].y);
 if(H.type==1)for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];assert(real[e]==((H.c[i]==-3||H.c[j]==-3)+((H.c[i]==0&&H.c[j]==-3)||(H.c[j]==0&&H.c[i]==-3)))%3);}}
}
void initPrice(I35 const&w,int kval){I35 cur;for(int i=0;i<35;i++)cur[i]=(w[i]+kval)%3;if(zready&&cur==last)return;last=cur;zready=true;price={};int A[21]{};for(int e=1;e<21;e++){for(int t=0;t<35;t++)A[e]+=ai[e][t]*cur[t];A[e]%=3;if(A[e]==1)price.x|=1u<<e;else if(A[e]==2)price.y|=1u<<e;}for(int t=0;t<35;t++)assert((A[te[t][0]]+A[te[t][1]]+A[te[t][2]])%3==cur[t]);}
std::unordered_map<unsigned,std::vector<C3>> memo;I7 actualdeg;unsigned star[7];
bool test(vector<int>const&D,vector<int>const&H,vector<int>const&O){visits++;C3 v=price;for(int r:D)v=plus(v,row[r]);for(int r:H)v=plus(v,row[r]);for(int r:O)v=plus(v,row[r]);unsigned q=0;for(int i=0;i<7;i++){assert(actualdeg[i]>=0&&actualdeg[i]<=15);q|=unsigned(actualdeg[i])<<(4*i);}auto it=memo.find(q);if(it==memo.end()){auto&L=memo[q];auto rec=[&](auto&&self,int i,int b,C3 m)->void{if(i==7){if(!b)L.push_back(m);return;}for(int t=0;t<=min(actualdeg[i],b);t++)self(self,i+1,b-t,plus(m,starm[i][t]));};rec(rec,0,b,{});it=memo.find(q);}
 const int d=(h-k)%3<0?(h-k)%3+3:(h-k)%3;const int m=P+b+d;for(auto u:it->second){auto p=plus(v,u);const unsigned bits[3]={ALL^(p.x|p.y),p.x,p.y};int n[3]={__builtin_popcount(bits[0]),__builtin_popcount(bits[1]),__builtin_popcount(bits[2])};for(int j=0;j<3;j++){int s=n[(j+1)%3]+2*n[(j+2)%3],left=m-s;if(left<0||left%3)continue;int need=0,mandatory=0;bool ok=true;for(int a=0;a<7;a++){auto mask=star[a];int rv=__builtin_popcount(mask&bits[(j+1)%3])+2*__builtin_popcount(mask&bits[(j+2)%3]);if(rv>actualdeg[a]+P+d){ok=false;break;}mandatory+=rv>actualdeg[a]+P;need+=max(0,actualdeg[a]-rv);}if(ok&&mandatory<=2&&need<=2*left){pass++;return true;}}}return false;}
void starprep(){for(int e=0;e<21;e++){star[edgeP[e][0]]|=1u<<e;star[edgeP[e][1]]|=1u<<e;}}
}
