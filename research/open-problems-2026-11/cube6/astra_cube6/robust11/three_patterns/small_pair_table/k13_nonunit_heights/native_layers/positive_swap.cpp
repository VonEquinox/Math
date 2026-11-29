#include "paircore.hpp"
#include <unordered_map>
using W=uint64_t;
W code[462];unordered_map<W,vector<pair<int,int>>>twoid;
int main(int ac,char**av){init();ifstream s(av[1]);string l;getline(s,l);auto a=l.find("original unit ids");assert(a!=string::npos);vector<int> orig;while(a<l.size()&&!(l[a]>='0'&&l[a]<='9'))a++;while(a<l.size()){int m=0;while(a<l.size()&&l[a]>='0'&&l[a]<='9')m=m*10+(l[a++]-'0');orig.push_back(m);while(a<l.size()&&l[a]==' ')a++;}
 I35 origT{};for(int j:orig)for(int t=0;t<35;t++)origT[t]+=rr[j].T[t];
 for(int j=0;j<462;j++){for(int t=0;t<7;t++)code[j]|=W(rr[j].S[t])<<(2*t);for(int t=0;t<21;t++)code[j]|=W(rr[j].P[t])<<(2*t+14);}
 for(int j=0;j<462;j++)for(int v=j;v<462;v++)twoid[code[j]+code[v]].emplace_back(j,v);
 int k=atoi(av[2]),h=atoi(av[3]),found=0;set<pair<int,int>> hs;
 for(int i=0;i<orig.size();i++)for(int j=0;j<=i;j++)for(int l=0;l<=(j?j-1:0);l++){if(i==j||l==j)continue;int origs[]={orig[i],orig[j],orig[l]};W A=code[origs[0]]+code[origs[1]]+code[origs[2]];for(int e=1;e<21;e++)for(int dt=-3;dt<=3;dt++)for(int p=0;p<=1;p++){if(p==0&&e>1)continue;if(h+dt<1||h+dt>=k)continue;if(hs.count({p,h+dt}))continue;if(p&&((A>>(14+2*e))&3)==3)continue;int w=int((A>>14)&3)+dt;if(w<0||w>3)continue;W B=A+dt*(W(1)<<14)+W(p)*(W(1)<<(14+2*e));for(int n=0;n<462;n++){auto it=twoid.find(B-code[n]);if(it==twoid.end())continue;for(auto[v,u]:it->second){bool ok=true;for(int t=0;t<35;t++)if(origT[t]-rr[origs[0]].T[t]-rr[origs[1]].T[t]-rr[origs[2]].T[t]+rr[n].T[t]+rr[v].T[t]+rr[u].T[t]<k){ok=false;break;}if(!ok)continue;vector<int> deck=orig;deck[i]=n;deck[j]=v;deck[l]=u;for(int s=1;s<128;s++)if(__builtin_popcount((unsigned)s)<=3){int w=0;for(int v:deck)w+=pv(rr[v].c,s);if(s==3)assert(w==h+dt);else if(__builtin_popcount((unsigned)s)==1)assert(w==k);else if(__builtin_popcount((unsigned)s)==2)assert(w==k+(p&&(s==((1<<edgeP[e][0])|(1<<edgeP[e][1])))));else assert(w>=k);}hs.insert({p,h+dt});cout<<"TRUE native k "<<k<<" h "<<h+dt<<" P "<<p<<" surplus-edge "<<e<<" rows";for(int v:deck)cout<<' '<<v;cout<<endl;break;}if(hs.count({p,h+dt}))break;}}}
 cout<<"COMPLETE "<<hs.size()<<" genuine profiles"<<endl;return 0;}
