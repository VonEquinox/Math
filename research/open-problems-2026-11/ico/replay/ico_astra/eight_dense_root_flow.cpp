// Complete physical geometry of every edge of actual equal-q clusters PLUS half rank >=10. Source-positive circuits' distribution to genuine vertices is still relaxed, never a positive construction. For every failed profile/configuration supply the tiny Hall cut from its residual graph or an actual geometric contradiction.
#define main earlier_flow_main
#include "eight_mirror_capacity.cpp"
#undef main
struct RootC {int perp;vector<int>dirs,native,sig;};
struct Tab {vector<int>g,wt;int k,e;vector<RootC>cfg;vector<vector<bool>> fits;};map<vector<int>,Tab>tbl;
int main(int ac,char**av){
 assert(ac==5);ifstream cf(av[1]),src(av[2]);ofstream out(av[3]),proof(av[4]);int n;
 while(cf>>n){vector<int>g(n),wt(n);int K=1,e=0;for(int i=0;i<n;i++){cf>>g[i];wt[i]=K;K*=g[i]+1;e+=g[i]*(g[i]-1)/2;}Tab T{g,wt,K,e};T.fits.assign(K,vector<bool>(K));for(int s=0;s<K;s++)for(int z=0;z<K;z++){bool good=1;for(int j=0;j<n;j++){int a=s/wt[j]%(g[j]+1),b=z/wt[j]%(g[j]+1);good&=!a||a==b;}T.fits[s][z]=good;}
 int L;cf>>L;for(int l=0;l<L;l++){RootC c;c.dirs.resize(e);c.native.resize(K);c.sig.resize(30);cf>>c.perp;for(int&i:c.dirs)cf>>i;for(int &i:c.native)cf>>i;for(int&i:c.sig)cf>>i;T.cfg.push_back(c);}tbl.emplace(g,move(T));}
 string line;map<vector<int>,int>cache;vector<vector<int>>cert;long long all=0,no=0,dense=0,views=0,qu=0;map<vector<int>,int>minus;
 while(getline(src,line)){istringstream ss(line);int id,ix,z,N,h;string mult;ss>>id>>ix>>z>>mult>>N>>h;vector<int>g0(z,-1),C(N);for(int i=0;i<16;i++)for(int k=0;k<mult[i]-'a';k++)g0.push_back(i);for(int&c:C)ss>>c;all++;vector<vector<int>>G;
 for(int j=0;j<16;j++){vector<int>B;for(int k=0;k<11;k++)if(g0[k]==j)B.push_back(k);if(B.size()<2)continue;int m=0,t=0;for(int c:C)if(c>>B[0]&1)m++,t+=pc(c)<=3;if(max(m-(N-30),t-(h-10))>=6)G.push_back(B);}
 if(G.empty()){out<<id<<" 2 -1 0\n";continue;}dense++;sort(G.begin(),G.end(),[](auto&A,auto&B){return A.size()>B.size()||A.size()==B.size()&&A<B;});vector<int>gs;for(auto&A:G)gs.push_back(A.size());auto&X=tbl.at(gs);n=G.size();int req=0,r=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,r++){int m=0,t=0;for(int c:C)if(c>>G[i][0]&1&&c>>G[j][0]&1)m++,t+=pc(c)<=3;if(max(m-(N-30),t-(h-10))>=1)req|=1<<r;}
 int K=X.k;vector<int>ch(2*K);for(int c:C){int s=0;for(int i=0;i<n;i++)for(int j=0;j<gs[i];j++)if(c>>G[i][j]&1)s+=X.wt[i]*(1+j);ch[s+K*(pc(c)>3)]++;}
 vector<int>key{n};key.insert(key.end(),gs.begin(),gs.end());key.push_back(req);key.insert(key.end(),ch.begin(),ch.end());auto[it,fresh]=cache.emplace(key,cache.size());int pid=it->second;if(fresh){vector<int>cc;
  for(auto &x:X.cfg){views++;if(req&~x.perp){cc.push_back(0);continue;}
   int s=3*K,t=s+1,sh=t+1,lo=sh+1;Din H(lo+1);H.add(s,sh,30);H.add(s,lo,20);for(int j=0;j<K;j++)if(x.native[j])H.add(2*K+j,t,x.native[j]);for(int j=0;j<2*K;j++)if(ch[j]){H.add(j<K?sh:lo,j,ch[j]);for(int k=0;k<K;k++)if(x.native[k]&&X.fits[j%K][k])H.add(j,2*K+k,30);}
   int fl=H.flow(s,t);if(fl==30){cc.push_back(-1);continue;}qu++;int cut=0;for(int i=0;i<K;i++)if(x.native[i]&&H.lv[2*K+i]<0)cut|=1<<i;assert(cut);int d=0,cs=0,cl=0;for(int j=0;j<K;j++){if(cut>>j&1)d+=x.native[j];bool ok=false;for(int k=0;k<K;k++)if((cut>>k&1)&&X.fits[j][k])ok=true;if(ok)cs+=ch[j],cl+=ch[j+K];}assert(d>cs+min(cl,20));cc.push_back(cut);
  }assert(pid==(int)cert.size());cert.push_back(cc);proof<<pid<<" "<<key.size();for(int v:key)proof<<" "<<v;proof<<" "<<cc.size();for(int v:cc)proof<<" "<<v;proof<<"\n";}
 int good=count(cert[pid].begin(),cert[pid].end(),-1);out<<id<<" "<<(!good)<<" "<<pid<<" "<<good<<"\n";no+=!good;minus[gs]+=!good;
 }cout<<"PASS actual all-edge root-clique hemispheres & joint short/long Hall: all "<<all<<" dense "<<dense<<" excluded "<<no<<" complete profiles "<<cache.size()<<" physical configurations tested "<<views<<" nontrivial direct Hall cuts "<<qu<<"; by group sizes";for(auto&[a,b]:minus){cout<<" [";for(int x:a)cout<<x;cout<<"]:"<<b;}cout<<endl;}
