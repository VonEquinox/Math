// Within DI: with D (unoriented triples) and u (their owner multiplicities) fixed,
// subtract their entire triangle boundaries and owner-stars. Each true new orientation
// then ADDS a single opposite edge in F3, permitting a sharp capped wrapping test.
namespace OB{
using C=PJoint::C3;unsigned edge[35][7];C negTri[35];bool ready=false;long long looked=0,allowed=0;
void prep(){if(ready)return;Tight41::prep();ready=true;for(int t=0;t<35;t++){unsigned m=0;for(int q:te[t])m|=1u<<q;negTri[t]={0,m};for(int i:tc[t]){int x=-1,y=-1;for(int j:tc[t])if(i!=j)(x<0?x:y)=j;edge[t][i]=1u<<ep[x][y];int rrid=r3[t][i];auto v=PJoint::plus(PJoint::plus(PJoint::starm[i][1],negTri[t]),{edge[t][i],0});assert(v.x==PJoint::row[rrid].x&&v.y==PJoint::row[rrid].y);}}}
int best(int n1,int n2,int d){int a=min(n2,d);d-=a;int b=min(n1,d/2);d-=2*b;int w=a+b+d/3;return w;}
bool may(C v,Deck const&ds,int at,I7 const&u){if(b>4)return true;unsigned m1=0,m2=0;int d=cnt[3]-at;for(int q=at;q<cnt[3];q++){int t=ds[q];unsigned m=0;for(int i:tc[t])if(u[i])m|=edge[t][i];if(!m)return false;m2|=m1&m;m1|=m;}int lim=P+(h-k+99)%3;
 const auto&L=Tight41::possibilities(oi);looked++;for(C q:L){C w=PJoint::plus(v,q);unsigned B[3]{PJoint::ALL^(w.x|w.y),w.x,w.y};int n[3]={__builtin_popcount(B[0]),__builtin_popcount(B[1]),__builtin_popcount(B[2])};for(int j=0;j<3;j++){int a=(j+1)%3,b0=(j+2)%3,cst=n[a]+2*n[b0]+d;if((cst-lim)%3||cst-3*best(n[a],n[b0],d)>lim)continue;if(__builtin_popcount(B[a]&~m2)+2*__builtin_popcount(B[b0]&~m1)>lim)continue;allowed++;return true;}}return false;}
C start(vector<int>const&E,Deck const&ds){prep();C v=PJoint::price;for(int i=0;i<7;i++)v=PJoint::plus(v,PJoint::starm[i][ui[i]]);for(int r:E)v=PJoint::plus(v,PJoint::row[r]);for(int r:exrows)v=PJoint::plus(v,PJoint::row[r]);for(int j=0;j<cnt[3];j++)v=PJoint::plus(v,negTri[(int)ds[j]]);return v;}
}
