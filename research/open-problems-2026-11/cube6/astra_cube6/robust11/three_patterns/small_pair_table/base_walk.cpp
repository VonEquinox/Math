/* Constructive Monte Carlo source of real, unpunctured, 5D base covers. Every single retained sample verified exactly at 31 points; negatives have no use. */
#include <bits/stdc++.h>
using namespace std;using W=unsigned;int main(int argc,char**av){int k=atoi(av[1]),goal=atoi(av[2]),nmax=atoi(av[3]);mt19937_64 rng(141559+k+goal);ifstream f(av[4]),s(av[5]);int d;unsigned long long mm;vector<W>catalog;map<W,int>id;
 while(f>>d){array<int,5>a;for(int&v:a)f>>v;f>>mm;do{W w=0;for(int v=1;v<32;v++){int z=0;for(int j=0;j<5;j++)if(v>>j&1)z+=a[j];if(z==d)w|=1u<<(v-1);}id[w]=catalog.size();catalog.push_back(w);}while(next_permutation(a.begin(),a.end()));}assert(id.size()==2629);
 vector<vector<W>>seeds;string line;while(getline(s,line)){stringstream ss(line);W m;vector<W>a;while(ss>>m)a.push_back(m);if(a.size()==goal||a.size()+1==goal){if(a.size()+1==goal)a.push_back(catalog[rng()%catalog.size()]);seeds.push_back(a);}}
 if(seeds.empty())return 2;vector<W>front;set<vector<W>>seen;int i0=0,steps=0;for(int run=0;seen.size()<nmax&&run<5000000;run++){if(run%1000==0)front=seeds[rng()%seeds.size()];int skip=(rng()%3==0?2:1);int j=rng()%goal,l=rng()%goal;if(j==l)skip=1;
 int hits[31]={};for(int t=0;t<goal;t++)if(t!=j&&(skip==1||t!=l))for(W z=front[t];z;z&=z-1)hits[__builtin_ctz(z)]++;
 W d1=0,d2=0;for(int t=0;t<31;t++){if(hits[t]<k)d1|=1u<<t;if(hits[t]<k-1)d2|=1u<<t;assert(hits[t]>=k-skip);}
 vector<W>cand;auto get=[&](W need){cand.clear();for(W m:catalog)if((m&need)==need)cand.push_back(m);};
 W c=0;if(skip==1){get(d1);if(!cand.empty())c=cand[rng()%cand.size()];if(!c)continue;front[j]=c;}
 else{get(d2);const auto first=cand;for(int e=0;e<35&&!c;e++){W o=first[rng()%first.size()];get(d2|(d1&~o));if(cand.empty())continue;c=cand[rng()%cand.size()];front[j]=o;front[l]=c;}if(!c)continue;}
 steps++;if(steps%3==0){auto v=front;sort(v.begin(),v.end());if(seen.insert(v).second){for(int t=0;t<31;t++){int h=0;for(W m:v)h+=(m>>t)&1;assert(h>=k);}for(W m:v)cout<<m<<' ';cout<<'\n';}if(steps%1000==0&&seeds.size()<10000)seeds.push_back(v);}
 }cerr<<"sample base "<<k<<" size "<<goal<<" unique "<<seen.size()<<" steps "<<steps<<endl;}
