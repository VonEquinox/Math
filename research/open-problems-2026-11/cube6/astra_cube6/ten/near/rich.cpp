// Exact small-profile feasibility: sum orbitwise fixed mass, interval closure,
// joint GF(2) for all fixed individual counts, permanently branch on one bin.
// Full graph automorphism lets us fix one member of one selected complete orbit only.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}const U ALL=(U(1)<<63)-1;struct Gr{int t,q;vector<int>a;U un=0,in=0;};vector<U>H,L;array<int,63>reg,D,up;int cap,G0;long long nodes,wvis;vector<int>wit,sel;int anchor=1;

vector<array<unsigned char,63>>Y;vector<array<short,1400>>cost;vector<int>needlo,needhi;
void dirs(const map<int,vector<int>>&orb){set<array<unsigned char,63>>seen;vector<int>V;for(int v=1;v<128;v++)if(pc(v)<=3)V.push_back(v);auto add=[&](array<unsigned char,63>a){if(*max_element(a.begin(),a.end())&&*max_element(a.begin(),a.end())!=*min_element(a.begin(),a.end()))seen.insert(a);};
 for(int mask=1;mask<128;mask++){if(pc(mask)>3)continue;array<unsigned char,63>a{},f{},s{},t{};for(int j=0;j<63;j++){auto z=pc(V[j]&mask);a[j]=z%2;f[j]=z==1;s[j]=z==0;t[j]=z==2;}add(a);add(f);add(s);add(t);
  if(pc(mask)<=2)for(U l:L){auto a1=a,f1=f;for(int j=0;j<63;j++)if(!(l>>j&1))a1[j]=f1[j]=0;add(a1);add(f1);}}
 for(auto&[m,ids]:orb)if(m==ids[0]){array<unsigned char,63>a{};for(int j=0;j<63;j++)a[j]=(H[m]>>j)&1;add(a);}
 // Exact harmonic weight on all 21 projected five-cubes.
 for(int i=0;i<7;i++)for(int j=0;j<i;j++){array<unsigned char,63>a{};for(int k=0;k<63;k++)if(!((V[k]>>i^V[k]>>j)&1)){int n=pc(V[k])-((V[k]>>i)&1);n=min(n,6-n);a[k]=n==1?12:n==2?3:2;}add(a);}
 Y.assign(seen.begin(),seen.end());assert(Y.size()<1400);cost.resize(orb.rbegin()->first+1);for(auto&[id,op]:orb)for(int r=0;r<(int)Y.size();r++){int tot=0;for(U m=H[id];m;m&=m-1)tot+=Y[r][__builtin_ctzll(m)];cost[id][r]=tot;}
}
bool rich(vector<Gr>&gg,const vector<int>&sl){int R=Y.size();vector<int>lo(R),hi(R),rank(R);for(int r=0;r<R;r++){lo[r]=hi[r]=inner_product(Y[r].begin(),Y[r].end(),D.begin(),0);int a[64],b[64]={};fill(a,a+64,30);for(int i=0;i<63;i++)a[reg[i]]=min(a[reg[i]],(int)Y[r][i]),b[reg[i]]=max(b[reg[i]],(int)Y[r][i]);for(int l=0;l<sl.size();l++)lo[r]+=sl[l]*a[l],hi[r]+=sl[l]*b[l];rank[r]=r;}
 for(int it=0;it<3;it++){bool ch=false;vector<pair<double,int>>ggap;for(auto r:rank){int minv=0,maxv=0,spread=0;vector<int>mn(gg.size(),500),mx(gg.size(),0);for(int t=0;t<gg.size();t++){auto&b=gg[t];for(int j:b.a){int v=cost[j][r];mn[t]=min(mn[t],v);mx[t]=max(mx[t],v);}minv+=b.q*mn[t];maxv+=b.q*mx[t];spread=max(spread,mx[t]-mn[t]);}if(maxv<lo[r]||minv>hi[r])return false;
 int lower=maxv-lo[r],upper=hi[r]-minv;ggap.emplace_back(double(min(lower,upper))/(.1+spread),r);if(spread<=min(lower,upper))continue;
 for(int t=0;t<gg.size();t++){auto&b=gg[t];if(b.a.size()==1)continue;int n=b.a.size();b.a.erase(remove_if(b.a.begin(),b.a.end(),[&](int id){int v=cost[id][r];return v<mx[t]-lower||v>mn[t]+upper;}),b.a.end());if(b.a.empty())return false;ch|=b.a.size()<n;}}
 if(!ch)break;sort(ggap.begin(),ggap.end());rank.clear();for(int i=0;i<min(100,(int)ggap.size());i++)rank.push_back(ggap[i].second);}
 return true;
}
int solve(vector<Gr> g){if(nodes++>=cap)return 2;int mi[63],mx[63];U eq,tar;
 for(int it=0;;it++){fill(mi,mi+63,0);fill(mx,mx+63,0);for(auto&b:g){U mn=ALL,u=0;for(int j:b.a)mn&=H[j],u|=H[j];b.in=mn;b.un=u;for(U v=u;v;v&=v-1)mx[__builtin_ctzll(v)]+=b.q;for(U v=mn;v;v&=v-1)mi[__builtin_ctzll(v)]+=b.q;}
  U force=0,ban=0;eq=tar=0;for(int i=0;i<63;i++){int a=max(mi[i],D[i]),b=min(mx[i],up[i]);if(a>b)return 0;if(a==mx[i])force|=U(1)<<i;if(b==mi[i])ban|=U(1)<<i;if(a==b){eq|=U(1)<<i;if(a&1)tar|=U(1)<<i;}}
  bool ch=false;for(auto&b:g)if(b.a.size()>1){U plus=force&b.un,minus=ban&~b.in;int old=b.a.size();b.a.erase(remove_if(b.a.begin(),b.a.end(),[&](int j){return (H[j]&plus)!=plus ||(H[j]&minus);}),b.a.end());if(b.a.empty())return 0;ch|=b.a.size()<old;}
  if(!ch)break;
 }
 if(eq){U bs[63]={};auto elim=[&](U v,bool put){while(v){int k=__builtin_ctzll(v);if(!bs[k]){if(put)bs[k]=v;break;}v^=bs[k];}return v;};for(auto&b:g){U a=H[b.a[0]];if(b.q%2)tar^=a&eq;for(int j:b.a)elim((H[j]^a)&eq,true);}if(elim(tar,false))return 0;}
 int t=-1;for(int i=0;i<(int)g.size();i++)if(g[i].a.size()>1&&(t<0||g[i].a.size()<g[t].a.size()))t=i;
 if(t<0){wit.clear();for(auto&b:g)for(int i=0;i<b.q;i++)wit.push_back(b.a[0]);for(int i=0;i<63;i++){int v=0;for(int j:wit)v+=(H[j]>>i)&1;assert(v>=D[i]&&v<=up[i]);}return 1;}
 Gr b=g[t];g.erase(g.begin()+t);int k=g.size();if(b.q>1)g.push_back(b);g.push_back({b.t,1,{0}});bool sub=0;for(int z=0;z<b.a.size();z++){if(nodes>=cap)return 2;g.back().a[0]=b.a[z];if(b.q>1){g[k].q=b.q-1;g[k].a.assign(b.a.begin()+z,b.a.end());}int a=solve(g);if(a==1)return 1;if(a==2)sub=1;}return sub?2:0;
}
int main(int ac,char**av){cap=atoi(av[4]);anchor=ac>5?atoi(av[5]):1;U v;{ifstream f("nonedge.bin",ios::binary);while(f.read((char*)&v,8))H.push_back(v);}ifstream o(av[3]);int h,n,m;o>>G0>>h>>n>>m;vector<int>d(n);for(int&i:d)o>>i;for(int i=0;i<n;i++){o>>v;L.push_back(v);for(U s=v;s;s&=s-1)reg[__builtin_ctzll(s)]=i;}
 map<int,vector<int>>orb;for(int i=0;i<m;i++){int w,k,z;o>>w>>k;for(int l=0;l<n;l++)o>>z;vector<int>js(k);for(int&j:js)o>>j;sort(js.begin(),js.end());for(int j:js)orb[j]=js;}
 {ifstream f("six10.graphs");int g,m,e,oo,s;while(f>>g>>m>>e>>oo>>s){array<int,63>a;for(int&v:a)f>>v;if(g==G0)D=a;}}
 dirs(orb);ifstream f(av[1]);ofstream out(av[2]);int g,y,s,num=0,opened=0;while(f>>g>>y>>s){vector<Gr>a;for(int i=0;i<s;i++){int t,q,k;f>>t>>q>>k;a.push_back({t,q,vector<int>(k)});}for(auto&b:a)for(int&j:b.a)f>>j;
 vector<Gr>gg=a;vector<int>sl(n);for(auto&b:gg){for(int i=0;i<n;i++){int z=pc(L[i]&H[b.a[0]]);for(int j:b.a)assert(pc(L[i]&H[j])==z);sl[i]+=z*b.q;}}for(int i=0;i<n;i++){sl[i]-=d[i];assert(sl[i]>=0);}for(int i=0;i<63;i++)up[i]=D[i]+sl[reg[i]];
 if(anchor){int j=-1;for(int k=0;k<s;k++){auto&b=gg[k];sort(b.a.begin(),b.a.end());assert(b.a==orb.at(b.a[0]));if(j<0||b.a.size()>gg[j].a.size())j=k;}auto&b=gg[j];if(b.q>1){b.q--;gg.push_back({b.t,1,{b.a[0]}});}else b.a.resize(1);}
 nodes=0;int v=rich(gg,sl)?solve(gg):0;wvis+=nodes;num++;if(v==1){cout<<"WITNESS "<<g<<" opt "<<y<<" noncut";for(int j:wit)cout<<' '<<j;cout<<endl;return 0;}if(v==2){opened++;out<<g<<' '<<y<<' '<<s;for(auto&b:a)out<<' '<<b.t<<' '<<b.q<<' '<<b.a.size();for(auto&b:a)for(int j:b.a)out<<' '<<j;out<<'\n';}if(num%10000==0){cout<<num<<" open "<<opened<<" visited "<<wvis<<endl;out.flush();}}
 cout<<"TOTAL "<<num<<" certified empty "<<num-opened<<" open "<<opened<<" native joint nodes "<<wvis<<endl;}
