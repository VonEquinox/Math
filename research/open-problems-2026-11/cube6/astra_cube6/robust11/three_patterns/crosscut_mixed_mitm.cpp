// Nonnegative multisets of excess visits, fixed split of 62 vertices. No symmetry assumed of candidate solution.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;const int M=54;
struct S{int x,y,z,f,g;};S add(S a,S b){int u=a.y+b.y,v=((u+0x333333)&0x888888)>>3;int z=a.z+b.z;return {a.x^b.x,u-5*v,z>=12?z-12:z,a.f+b.f,a.g+b.g};}S neg(S a){int y=0;for(int j=0;j<6;j++){int d=(a.y>>(4*j))&15;assert(d<5);y+=(d?5-d:0)<<(4*j);}return {a.x,y,a.z?12-a.z:0,-a.f,-a.g};}
U key(S a){assert(unsigned(a.f+100)<256&&unsigned(a.g+100)<256);return U(a.x)|(U(a.y)<<16)|(U(a.z)<<40)|(U(a.f+100)<<44)|(U(a.g+100)<<52);}
struct V{int id,a,b;S pos,inv;};struct T{int id,a,b;S s;U hits=0;};struct J{int id,a,b;};struct E{int prev;unsigned char n,p[27];};struct Tab{unordered_map<U,int>I;vector<E>D;};
vector<V>v[2];vector<T>Q;Tab mp[2][M][M];vector<J>requests[2][M][M];bool small[2][M][M]{},ok[M][M]{};U cnt[2][M][M]{},vis[2][2]{};unsigned char P[27];int A,B;ofstream proof;
void rd(istream&f,S&s){f>>s.x>>s.y>>s.z>>s.f>>s.g;}
void go(int mode,int side,int start,int d,int a,int b,S s){if(!ok[a][b])return;vis[mode][side]++;if(mode==0&&small[side][a][b]){auto&tab=mp[side][a][b];auto h=key(s);auto f=tab.I.find(h);E e;e.prev=f==tab.I.end()?-1:f->second;e.n=d;memcpy(e.p,P,d);tab.I[h]=tab.D.size();tab.D.push_back(e);}
 if(mode==1)for(auto j:requests[side][a][b]){auto&tab=mp[1-side][j.a][j.b];auto f=tab.I.find(key(add(Q[j.id].s,s)));if(f==tab.I.end())continue;for(int i=f->second;i>=0;i=tab.D[i].prev){Q[j.id].hits++;proof<<j.id<<" E";auto&e=tab.D[i];for(int h=0;h<e.n;h++)proof<<' '<<int(e.p[h]);for(int h=0;h<d;h++)proof<<' '<<int(P[h]);proof<<'\n';}}
 for(int j=start;j<int(v[side].size());j++){auto&w=v[side][j];int ca=a+w.a,cb=b+w.b;if(ca>A||cb>B||!ok[ca][cb])continue;P[d]=w.id;go(mode,side,j,d+1,ca,cb,add(s,mode?w.inv:w.pos));}}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);proof.open(av[2]);int n[2],m;f>>n[0]>>n[1]>>m;assert(n[0]+n[1]==228);for(int k=0;k<2;k++)for(int i=0;i<n[k];i++){V s;f>>s.id>>s.a>>s.b;rd(f,s.pos);s.inv=neg(s.pos);v[k].push_back(s);}for(int i=0;i<m;i++){T t;f>>t.id>>t.a>>t.b;rd(f,t.s);assert(t.id==i);A=max(A,t.a);B=max(B,t.b);Q.push_back(t);}assert(A<M&&B<M);
 for(int k=0;k<2;k++){cnt[k][0][0]=1;for(auto s:v[k])for(int a=s.a;a<=A;a++)for(int b=s.b;b<=B;b++)cnt[k][a][b]+=cnt[k][a-s.a][b-s.b];}
 for(auto t:Q)for(int a=0;a<=t.a;a++)for(int b=0;b<=t.b;b++){int c=t.a-a,d=t.b-b;U n0=cnt[0][a][b],n1=cnt[1][c][d];if(!n0||!n1)continue;if(n0<=n1){small[0][a][b]=1;requests[1][c][d].push_back({t.id,a,b});}else{small[1][c][d]=1;requests[0][a][b].push_back({t.id,c,d});}}
 for(int mode=0;mode<2;mode++)for(int k=0;k<2;k++){memset(ok,0,sizeof(ok));for(int a=A;a>=0;a--)for(int b=B;b>=0;b--){ok[a][b]=mode?!requests[k][a][b].empty():small[k][a][b];for(auto s:v[k])if(a+s.a<=A&&b+s.b<=B&&ok[a+s.a][b+s.b]){ok[a][b]=1;break;}}
 go(mode,k,0,0,0,0,S{});if(!mode)for(int a=0;a<=A;a++)for(int b=0;b<=B;b++)if(small[k][a][b])assert(mp[k][a][b].D.size()==cnt[k][a][b]);cerr<<"stage "<<mode<<" half "<<k<<" visits "<<vis[mode][k]<<endl;}
 U total=0;int no=0;for(auto t:Q){cout<<"case "<<t.id<<" budgets "<<t.a<<' '<<t.b<<" lattice survivors "<<t.hits<<'\n';total+=t.hits;no+=!t.hits;}cout<<"DONE cases "<<Q.size()<<" rejected "<<no<<" survivors "<<total<<endl;return 0;}
