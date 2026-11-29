// Batch shifted-signature lookup for a common pair of costs. Each target is still checked exactly.
#define main previous_charge_main
#include "crosscut_mixed_mitm.cpp"
#undef main
struct X{int o,q,next;U k;};struct Table{vector<int>hd;vector<X>xs;vector<E>ob;};Table tb[2][M][M];vector<int>nx[M][M];
U mix(U a){a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;a*=0x94d049bb133111ebULL;return a^(a>>31);}
void visit(int mode,int side,int st,int d,int a,int b,S s){vis[mode][side]++;
 if(!mode&&small[side][a][b]){auto&t=tb[side][a][b];int j=t.ob.size();E e;e.n=d;memcpy(e.p,P,d);t.ob.push_back(e);S ns=neg(s);for(auto&q:Q){U h=key(add(q.s,ns));auto u=mix(h)&(t.hd.size()-1);t.xs.push_back({j,q.id,t.hd[u],h});t.hd[u]=t.xs.size()-1;}}
 if(mode&&small[1-side][A-a][B-b]){auto&t=tb[1-side][A-a][B-b];U h=key(s);for(int j=t.hd[mix(h)&(t.hd.size()-1)];j>=0;j=t.xs[j].next){auto&f=t.xs[j];if(f.k!=h)continue;Q[f.q].hits++;auto&e=t.ob[f.o];proof<<f.q<<" E";for(int i=0;i<e.n;i++)proof<<' '<<int(e.p[i]);for(int i=0;i<d;i++)proof<<' '<<int(P[i]);proof<<'\n';}}
 auto&l=nx[a][b];for(auto j=lower_bound(l.begin(),l.end(),st);j!=l.end();j++){auto&x=v[side][*j];assert(d<27);P[d]=x.id;visit(mode,side,*j,d+1,a+x.a,b+x.b,add(s,x.pos));}}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);proof.open(av[2]);int n[2],m;f>>n[0]>>n[1]>>m;assert(n[0]+n[1]==228);for(int k=0;k<2;k++)for(int i=0;i<n[k];i++){V t;f>>t.id>>t.a>>t.b;rd(f,t.pos);v[k].push_back(t);}for(int i=0;i<m;i++){T t;f>>t.id>>t.a>>t.b;rd(f,t.s);assert(t.id==i&&(!i||(A==t.a&&B==t.b)));A=t.a;B=t.b;Q.push_back(t);}assert(A<M&&B<M&&m);
 for(int k=0;k<2;k++){cnt[k][0][0]=1;for(auto&w:v[k])for(int a=w.a;a<=A;a++)for(int b=w.b;b<=B;b++)cnt[k][a][b]+=cnt[k][a-w.a][b-w.b];}
 U tsize=0;for(int a=0;a<=A;a++)for(int b=0;b<=B;b++){int c=A-a,e=B-b;U x=cnt[0][a][b],y=cnt[1][c][e];if(!x||!y)continue;int s=x>y;int l=s?c:a,h=s?e:b;U n=min(x,y);small[s][l][h]=1;auto&t=tb[s][l][h];t.ob.reserve(n);t.xs.reserve(n*m);U z=1;while(z<n*m*2)z*=2;t.hd.assign(z,-1);tsize+=n*m;}cerr<<"shifted hash "<<tsize<<endl;
 for(int mode=0;mode<2;mode++)for(int s=0;s<2;s++){memset(ok,0,sizeof(ok));for(int a=A;a>=0;a--)for(int b=B;b>=0;b--){nx[a][b].clear();ok[a][b]=mode?small[1-s][A-a][B-b]:small[s][a][b];for(int j=0;j<n[s];j++){auto&w=v[s][j];if(a+w.a<=A&&b+w.b<=B&&ok[a+w.a][b+w.b]){ok[a][b]=true;nx[a][b].push_back(j);}}}visit(mode,s,0,0,0,0,S{});if(!mode)for(int a=0;a<=A;a++)for(int b=0;b<=B;b++)if(small[s][a][b])assert(tb[s][a][b].ob.size()==cnt[s][a][b]);cerr<<"stage "<<mode<<" side "<<s<<" visits "<<vis[mode][s]<<endl;}
 U tot=0;int no=0;for(auto&t:Q){cout<<"case "<<t.id<<" budgets "<<t.a<<' '<<t.b<<" lattice survivors "<<t.hits<<'\n';tot+=t.hits;no+=!t.hits;}cout<<"DONE cases "<<Q.size()<<" rejected "<<no<<" survivors "<<tot<<endl;return 0;}
