#include <algorithm>
#include <array>
#include <string>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
using namespace std;using Q=array<signed char,120>;using Order=array<int,6>;int IX[10][10][10],fsg[6],isg[4],markCap,fixFirst,sd,nd,style=0;long long calls=0,terminal=0,eligible=0,basecount=0;set<Q> output;map<tuple<int,int,int>,long long>hist;map<int,long long>byA;int pop(int x){return __builtin_popcount(x);}int nz(int x){return (x>0)-(x<0);}int dd(const Q&w,int a,int b,int c){int i=IX[a][b][c];return nz(i)*w[abs(i)-1];}void set3(Q&w,int a,int b,int c,int val){int i=IX[a][b][c];assert(i);int v=nz(i)*val;auto& y=w[abs(i)-1];assert(y==9||y==v);y=v;}
struct Event{int mask,key;};int PM[32],rankA[16];vector<int>maths;
void decide(Q&w,int a,int b,int c,int d){set3(w,4+a,4+b,4+c,d*fsg[a]*fsg[b]*fsg[c]);}
// For i<j in the prior sweep ordering, p_j-p_i is negative tangent when increasing projection crosses equality. Therefore det(P_i,P_j,P_k) is sign(proj(k)-proj(i)), including 0 for a triple tie.
void finiteFlip(Q&w,const Order&o,int k,int n){for(int i=k;i<k+n;i++)for(int j=i+1;j<k+n;j++){assert(o[i]<o[j]);for(int l=0;l<6;l++)if(l!=i&&l!=j)decide(w,o[i],o[j],o[l],(l>=k+n)-(l<k));}}
void finish(const Q&w){terminal++;array<int,10>h{},ct{};int n=0,bn=0,z=0;for(auto v:w)assert(abs(v)<=1);for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++)if(dd(w,a,b,c)==0){int pos=0,neg=0;for(int i=0;i<10;i++)if(i!=a&&i!=b&&i!=c){int m=dd(w,a,b,i);pos|=m>0;neg|=m<0;}if(!pos||!neg)return;int k=0;while(k==a||k==b||k==c||!dd(w,a,b,k))k++;int x=dd(w,k,b,c),y=dd(w,k,c,a),z=dd(w,k,a,b);if(x*y>0&&y*z>0){h[a]++;h[b]++;h[c]++;n++;}bn++;}assert(n==8&&bn==10);basecount++;
for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++)for(int d=c+1;d<10;d++){int v=dd(w,b,c,d),x=-dd(w,a,c,d),y=dd(w,a,b,d),z=-dd(w,a,b,c);if(v*x>0&&x*y>0&&y*z>0){ct[a]++;ct[b]++;ct[c]++;ct[d]++;n++;}}
for(int A=0;A<10;A++)if(h[A]==3||h[A]==4){int N=n+ct[A]+h[A];hist[{A<4,h[A],N}]++;if(N<30)continue;eligible++;Q w1{};array<int,10>p;int j=0;p[j++]=A;for(int i=0;i<10;i++)if(i!=A)p[j++]=i;j=0;for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++)w1[j++]=dd(w,p[a],p[b],p[c]);output.insert(w1);}}
void search(const Order&o,const Q&ww,int inf,int hits,int inv,vector<Event>&wrd){calls++;if(hits>6)return;int missing=15-inv,need=6-hits;if(need>missing||need>(4-inf)*markCap+(missing-min(missing,(4-inf)*markCap))/3)return;
 int as=0;for(int i=0;i<5;i++)if(o[i]<o[i+1])as|=1<<i;
 if(!missing&&inf==4){if(hits==6)finish(ww);return;}
 if(inf<4){int allow=0;for(int i=0;i<5;i++)if((as>>i&1)&&fsg[o[i]]==-isg[inf]&&fsg[o[i+1]]==isg[inf])allow|=1<<i;for(int m:maths){int g=pop(m);if(inf==0&&m!=fixFirst||g>markCap||g>need||(m&~allow))continue;Order oo=o;Q q=ww;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){bool tie=j==i+1&&((m>>i)&1);set3(q,inf,4+o[i],4+o[j],isg[inf]*fsg[o[i]]*fsg[o[j]]*(!tie));}for(int i=0;i<5;i++)if(m>>i&1){finiteFlip(q,o,i,2);swap(oo[i],oo[i+1]);}vector<Event>e;search(oo,q,inf+1,hits+g,inv+g,e);}}
 if(!inf)return;for(int k=0;k<5;k++)if(as>>k&1)for(int g=2;g<=3&&k+g<=6;g++){
 if(g==3&&(need==0||!(as>>(k+1)&1)||fsg[o[k]]!=fsg[o[k+2]]||fsg[o[k]]==fsg[o[k+1]]))continue;int m=0;for(int j=0;j<g;j++)m|=1<<o[k+j];int key=style?64-m:m;bool allow=true;for(auto it=wrd.rbegin();it!=wrd.rend()&&!(it->mask&m);it++)if(style!=2&&it->key>key){allow=false;break;}if(!allow)continue;Order oo=o;Q q=ww;finiteFlip(q,o,k,g);reverse(oo.begin()+k,oo.begin()+k+g);wrd.push_back({m,key});search(oo,q,inf,hits+(g==3),inv+(g==3?3:1),wrd);wrd.pop_back();}}
int main(int ac,char**av){assert(ac>=4);sd=atoi(av[1]),nd=atoi(av[2]);style=ac>4?atoi(av[4]):0;int nn=0;for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++){nn++;array<int,3>v{a,b,c};do{IX[v[0]][v[1]][v[2]]=nn*((((v[0]>v[1])+(v[0]>v[2])+(v[1]>v[2]))%2)?-1:1);}while(next_permutation(v.begin(),v.end()));}for(int m=0;m<32;m++)if(!(m&(m<<1)))maths.push_back(m);Order o={0,1,2,3,4,5};int idx=0;for(int si=0;si<64;si++)for(int e=0;e<8;e++){isg[0]=1;for(int k=1;k<4;k++)isg[k]=(e>>(k-1)&1)?1:-1;int tr=0;for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)for(int c=b+1;c<4;c++)tr+=isg[a]==isg[c]&&isg[a]!=isg[b];if(tr!=2)continue;for(int k=0;k<6;k++)fsg[k]=(si>>k&1)?1:-1;for(int first:maths)if(first){bool y=true;for(int k=0;k<5;k++)if(first>>k&1)y&=(fsg[k]<0&&fsg[k+1]>0);if(!y)continue;if(idx++%nd!=sd)continue;fixFirst=first;markCap=pop(first);Q q;q.fill(9);for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){for(int c=b+1;c<4;c++)set3(q,a,b,c,0);for(int k=0;k<6;k++)set3(q,a,b,k+4,isg[a]*isg[b]*fsg[k]);}vector<Event>ev;search(o,q,0,0,0,ev);}}
 string out=av[3];ofstream f(out,ios::binary);for(const auto&q:output){for(int k=0;k<120;k+=4){unsigned char y=0;for(int j=0;j<4;j++)y|=(q[k+j]+1)<<(2*j);f.put(char(y));}}cout<<"COMPLETE n="<<nn<<" seeds "<<idx<<" shard/nd "<<sd<<"/"<<nd<<" style "<<style<<" DFS "<<calls<<" positive6+2 terminals "<<terminal<<" complete pos spans "<<basecount<<" qualified A with N>=30 "<<eligible<<" unique observed signs "<<output.size()<<endl;for(auto [g,v]:hist){auto[i,j,k]=g;cout<<"AonL/hA/N "<<i<<" "<<j<<" "<<k<<" charts "<<v<<endl;}}
