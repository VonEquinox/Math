// Exact template-guided two-branch conic decomposition of a single gamma face. A chosen binary inequality q*u_i >= p*u_l partitions the COMMON label height before any column is bounded. Both children contain all nonnegative linear combinations of their old rays plus every opposite-sign pair's boundary combination; no real factor is discarded. All dyadic rate bounds round UP against exact golden slack-ratio caps.
#include <cstdio>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>
#include <numeric>
#include <cassert>
#include <set>
#include <map>
#include <fstream>
#include <iostream>
using namespace std;const int Q=4096;using I=int64_t;using Int=__int128;using Ray=array<I,32>;using M=uint32_t;int RATIO[32][32][30],eid[32][30];vector<int>weight;int NE,targetDepth;FILE*bout,*audit;long long visited=0,splitCt=0,leaves=0;struct Candidate{int a,b,p,q;int merit=0;};
I bound512(Int x){assert(x>=0&&x<=(I(1)<<52));return I(x);}void primitive(Ray&v){I g=0;for(auto x:v)g=gcd(g,x);assert(g);for(I&x:v)x/=g;}
vector<uint16_t>caps(const vector<Ray>&v,M r,M c){vector<uint16_t>z(NE);for(M s=r;s;s&=s-1){int i=__builtin_ctz(s);M common=r;bool any=0;for(auto&a:v)if(a[i]){any=1;for(M b=common;b;b&=b-1){int l=__builtin_ctz(b);if(!a[l])common&=~(1u<<l);}}if(!any)continue;
 vector<array<I,3>>T;for(M b=common&~(1u<<i);b;b&=b-1){int l=__builtin_ctz(b);I x=0,y=1;for(auto&a:v)if(a[i]&&Int(a[i])*y>Int(x)*a[l])x=a[i],y=a[l];T.push_back({l,x,y});}
 for(M t=c;t;t&=t-1){int j=__builtin_ctz(t),u=eid[i][j];assert(u>=0);I zz=Q;for(auto [l,x,y]:T){Int b=(Int(RATIO[i][l][j])*x+y-1)/y;assert(b>0);if(b<zz)zz=I(b);}z[u]=zz;}}
 return z;}
I value(const vector<uint16_t>&z){I a=0;for(int j=0;j<NE;j++)a+=I(z[j])*weight[j];return a;}
pair<vector<Ray>,vector<Ray>>cut(const vector<Ray>&v,Candidate t){set<Ray>P,M;vector<int>p,m;vector<I>signs;for(int j=0;j<v.size();j++){auto&a=v[j];Int raw=Int(t.q)*a[t.a]-Int(t.p)*a[t.b];assert(raw<=(I(1)<<60)&&raw>=-(I(1)<<60));I s=raw;signs.push_back(s);if(s>=0)P.insert(a);if(s<=0)M.insert(a);if(s>0)p.push_back(j);if(s<0)m.push_back(j);}assert(!p.empty()&&!m.empty());
 for(int a:p)for(int b:m){I s=signs[a],z=-signs[b],g=gcd(s,z);s/=g;z/=g;Ray w{};for(int i=0;i<32;i++)w[i]=bound512(Int(v[a][i])*z+Int(v[b][i])*s);primitive(w);P.insert(w);M.insert(w);}return {vector<Ray>(P.begin(),P.end()),vector<Ray>(M.begin(),M.end())};}
void rec(int fid,const vector<Ray>&vs,M r,M c,int lev,int node,const vector<uint16_t>&z){visited++;I base=value(z);Candidate best{};I score=base*2;int bestDelta=-1;pair<vector<Ray>,vector<Ray>>B;vector<uint16_t>L,R;
 if(lev<targetDepth&&vs.size()>1&&vs.size()<=12){vector<Candidate>cand;for(M ss=r;ss;ss&=ss-1){int a=__builtin_ctz(ss);for(M tt=r;tt;tt&=tt-1){int b=__builtin_ctz(tt);if(b>=a)continue;for(auto [p,q]:vector<pair<int,int>>{{1,1},{1,2},{2,1},{1,3},{3,1},{2,3},{3,2},{1,4},{4,1}}){int u=0,v=0;for(auto&w:vs){Int s=Int(q)*w[a]-Int(p)*w[b];u+=s>0;v+=s<0;}if(!u||!v)continue;int gain=0;for(M cs=c;cs;cs&=cs-1){int j=__builtin_ctz(cs);gain+=weight[eid[a][j]]!=0;gain+=weight[eid[b][j]]!=0;}cand.push_back({a,b,p,q,1000*gain+25*min(u,v)-2*abs(p-q)});}}}
 sort(cand.begin(),cand.end(),[](auto x,auto y){if(x.merit!=y.merit)return x.merit>y.merit;return array<int,4>{x.a,x.b,x.p,x.q}<array<int,4>{y.a,y.b,y.p,y.q};});
 // Pruning tree exploration restricts strength only. Every chosen split still tests both sides.
 int tested=0;set<array<int,4>>used;for(auto t:cand){if(tested++>=30)break;auto A=cut(vs,t);auto w=caps(A.first,r,c),v=caps(A.second,r,c);I va=value(w),vb=value(v);int diff=0;for(int j=0;j<NE;j++){assert(w[j]<=z[j]&&v[j]<=z[j]);diff+=(z[j]-w[j])+(z[j]-v[j]);}I sc=max(va,vb)*2+min(va,vb)/16;
 if(!diff)continue;if(bestDelta<0||sc<score||sc==score&&diff>bestDelta){score=sc;best=t;bestDelta=diff;B=move(A);L=move(w);R=move(v);}}}
 if(bestDelta<0){fprintf(audit,"L %d %d\n",fid,node);fwrite(z.data(),sizeof(uint16_t),NE,bout);leaves++;return;}
 splitCt++;fprintf(audit,"C %d %d %d %d %d %d\n",fid,node,best.a,best.b,best.p,best.q);rec(fid,B.first,r,c,lev+1,node*2,L);rec(fid,B.second,r,c,lev+1,node*2+1,R);}
int main(int ac,char**av){assert(ac==5);FILE*fi=fopen(av[1],"r");assert(fi);for(int i=0;i<32;i++)for(int l=0;l<32;l++)for(int j=0;j<30;j++)fscanf(fi,"%d",&RATIO[i][l][j]);fclose(fi);bout=fopen(av[2],"wb");audit=fopen(av[3],"w");assert(bout&&audit);targetDepth=atoi(av[4]);ios::sync_with_stdio(false);cin>>NE;fill(&eid[0][0],&eid[0][0]+32*30,-1);for(int i=0;i<NE;i++){int a,b,w;cin>>a>>b>>w;eid[a][b]=i;weight.push_back(w);}int n;cin>>n;vector<pair<M,Ray>>all(n);for(auto&[r,a]:all){cin>>r;for(auto&v:a)cin>>v;}
 int nf;cin>>nf;I sum=accumulate(weight.begin(),weight.end(),I(0));for(int f=0;f<nf;f++){M r,c;cin>>r>>c;vector<Ray>v;for(auto&[m,a]:all)if(!(m&~r))v.push_back(a);assert(!v.empty());auto z=caps(v,r,c);int start=(value(z)*100>=34*sum*Q)?0:targetDepth; // split all faces currently using at least 0.34 of TOTAL weight (if using 10 labels this should use ~0.1) -- threshold below overridden.
 start=value(z)*100>=8*sum*Q?0:targetDepth;
 rec(f,v,r,c,start,1,z);}fclose(bout);fclose(audit);cout<<"PASS full shared component split forest, exact subset coefficient upper bounds; faces "<<nf<<" nodes "<<visited<<" true cuts "<<splitCt<<" quantified leaves "<<leaves<<" depth "<<targetDepth<<endl;}
