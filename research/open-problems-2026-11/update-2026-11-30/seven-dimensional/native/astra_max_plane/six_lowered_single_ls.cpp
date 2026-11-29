#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct H{U a,b;int den,c[8];};vector<H>A;mt19937_64 rng;int k,m,steps,cap,cutcap;
int ri(int n){return rng()%n;}int pc(U v){return __builtin_popcountll(v);}
int main(int argc,char**argv){if(argc<7)return 2;k=atoi(argv[1]);m=atoi(argv[2]);rng.seed(atoll(argv[3]));steps=atoi(argv[4]);cutcap=atoi(argv[5]);string prefix=argv[6];H s;while(cin>>s.a>>s.b>>s.den){for(int&i:s.c)cin>>i;if(!s.c[6])A.push_back(s);}int Wp[128]{};int N=A.size();vector<int> t(128),u(N),plane(m);vector<int> pts[10000];vector<bool> cut(N);for(int i=0;i<N;i++){for(int j=1;j<128;j++)if((j<64?A[i].a>>(j):A[i].b>>(j-64))&1)pts[i].push_back(j);cut[i]=pts[i].size()==64;}
auto K=[&](int j){return j==64?0:((j&63)==1?k-1:k);};auto add=[&](int i,int delta){u[i]+=delta;for(int s:pts[i])t[s]+=delta;};auto def=[&]{int d=0;for(int j=1;j<128;j++)d+=max(0,K(j)-t[j]);return d;};vector<int>bestp;int best=999,stale=0,rc=0;vector<int> taboo(N,-99);
for(int it=0;it<steps;it++){
 if(!it||stale>4000){fill(t.begin(),t.end(),0);fill(u.begin(),u.end(),0);fill(taboo.begin(),taboo.end(),-99);stale=0;rc++; fill(Wp,Wp+128,1); for(int j=0;j<m;j++){int y;if(!bestp.empty()&&ri(3)>0)y=bestp[j];else do{y=ri(N);}while(cut[y]&&u[y]>=cutcap);plane[j]=y;add(y,1);}}
 int ix=ri(m);
 if(it%9){int sz=0,largest=INT_MIN;for(int h=0;h<m;h++){int d=0;for(int j:pts[plane[h]])d-=t[j]<=K(j)?Wp[j]+3:0;d+=ri(3);if(d>largest){largest=d;sz=1;ix=h;}else if(d==largest&&ri(++sz)==0)ix=h;}}
 int old=plane[ix];add(old,-1);U az=0,bz=0,az2=0,bz2=0,aw=0,bw=0,aa=0,bb=0;
 U u0[7]{},u1[7]{}; int strength=1+ri(4);for(int j=1;j<128;j++){U b=U(1)<<(j%64);int h=t[j]; if(h<K(j)){for(int bit=0;bit<7;bit++)if((Wp[j]>>bit)&1)(j<64?u0[bit]:u1[bit])|=b;}if(h<K(j))(j<64?az:bz)|=b;if(h<K(j)-1)(j<64?az2:bz2)|=b;if(h==K(j))(j<64?aw:bw)|=b;if(ri(3)==0){if(h<=K(j))(j<64?aa:bb)|=b;}}
 int high=-1000000,ties=0,y=0;int pz=stale>300?9:14,pw=ri(5);int noise=stale%1000>880?7:1;bool kick=stale>100&&ri(20)==0;
 for(int i=0;i<N;i++){if(i==old||taboo[i]>it||cut[i]&&u[i]>=cutcap)continue;auto a=A[i].a,b=A[i].b;int z=(pc(a&az)+pc(b&bz))*pz+(pc(a&az2)+pc(b&bz2))*strength+(pc(a&aw)+pc(b&bw))*pw+(pc(a&aa)+pc(b&bb))*noise;for(int bit=0;bit<7;bit++)z+=(pc(a&u0[bit])+pc(b&u1[bit]))*(1<<bit)*2;if(kick)z+=ri(80);if(z>high){high=z;ties=1;y=i;}else if(z==high&&ri(++ties)==0)y=i;}
 plane[ix]=y;add(y,1);taboo[old]=it+1+ri(5);int d=def();stale++; if(it%27==26){for(int j=1;j<128;j++)if(t[j]<K(j))Wp[j]=min(126,Wp[j]+3);if(it%513==512)for(int j=1;j<128;j++)Wp[j]=max(1,(Wp[j]*3)/5);}if(d<best){best=d;bestp=plane;stale=0;cerr<<"new "<<k<<" "<<m<<" "<<it<<" "<<d<<" "<<rc<<"\n";ofstream o(prefix);o<<d<<"\n";for(int i:plane){o<<A[i].den;for(int c:A[i].c)o<<" "<<c;o<<"\n";}if(!d)return 0;}
}
}
