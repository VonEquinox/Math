// EXPERIMENTAL CONSTRUCTIVE only. Search for an original feasible completion among a supplied real physical catalogue. Failure is never an impossibility certificate. Save best fully checkable bitmask selection and true point heights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>
using namespace std;using U=uint64_t;struct B{U x,y;};int main(int ac,char**av){assert(ac>=4);ifstream f(av[1]);mt19937_64 rng(ac>4?strtoull(av[4],0,10):8181);int L,N;f>>L>>N;array<int,128>d{},cov{};for(int s=1;s<128;s++)f>>d[s];vector<B>X(N);vector<vector<int>>pts(N);for(int i=0;i<N;i++){f>>X[i].x>>X[i].y;for(int s=1;s<128;s++)if((s<64?X[i].x:X[i].y)>>(s%64)&1)pts[i].push_back(s);}assert(f);vector<int>sel(L),opt(L);vector<int>freq(N);int best=19999,D=0;auto start=chrono::steady_clock::now();auto add=[&](int j,int delta){for(int s:pts[j])cov[s]+=delta;};long long it=0;int prev=0,age=0;double secs=atof(av[3]);array<int,128>w{};for(int j=0;j<L;j++)sel[j]=rng()%N,add(sel[j],1),freq[sel[j]]++;auto rank=[&](int j,B const&s){return __builtin_popcountll(X[j].x&s.x)+__builtin_popcountll(X[j].y&s.y);};for(;;){if((it&255)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>secs)break;++it;int z=0,c2=0;for(int s=1;s<128;s++)if(cov[s]<d[s])z+=d[s]-cov[s],c2+=(d[s]-cov[s])*(d[s]-cov[s]);if(z<best){best=z;opt=sel;age=0;ofstream o(av[2]);o<<best<<"\n";for(int j:sel)o<<j<<" ";o<<"\n";for(int s=1;s<128;s++)o<<cov[s]<<" ";o<<"\n";if(!best)break;}if(z<prev)age=0;else age++;prev=z;if((it%900)==0||(age>55&&(rng()%41)==0)){for(int j:sel)add(j,-1),freq[j]--;int shake=(it%900)==0?L:2+rng()%max(1,L-1);for(int j=0;j<L;j++){sel[j]=(j<shake)?rng()%N:opt[j];add(sel[j],1);freq[sel[j]]++;}age=0;for(int s=1;s<128;s++)w[s]=w[s]*2/3;continue;}
 if((it&7)==0){int idx=0;for(int s=1;s<128;s++)if(cov[s]<d[s]&&int(rng()%++idx)==0)w[s]=min(31,w[s]+1);}
 int j=rng()%L;int old=sel[j];add(old,-1);freq[old]--;B S[7]{};int th=1+rng()%4;for(int s=1;s<128;s++){int miss=d[s]-cov[s];if(miss<=0)continue;auto place=[&](int k){if(s<64)S[k].x|=U(1)<<s;else S[k].y|=U(1)<<(s-64);};place(0);if(miss>=2)place(1);if(miss>=3)place(2);if(w[s]>=th)place(3);if(w[s]>=th+3)place(4);if(w[s]>=th+8)place(5);if((rng()&3)==0)place(6);}
 int cand=-1,mx=-10000,tie=0;const int q4=(it&63)<50?3:7,T=age>14&&((rng()&3)==0)?1:0;for(int h=0;h<N;h++){if(T&&h==old)continue;int t=19*rank(h,S[0])+8*rank(h,S[1])+7*rank(h,S[2])+q4*rank(h,S[3])+q4*rank(h,S[4])+q4*rank(h,S[5])+3*rank(h,S[6])-2*freq[h];if(t>mx){mx=t;cand=h;tie=1;}else if(t==mx&&rng()%++tie==0)cand=h;}assert(cand>=0);sel[j]=cand;add(cand,1);freq[cand]++;}
 cout<<"finite-primal slots "<<L<<" physical pool "<<N<<" swaps "<<it<<" best original deficit "<<best<<"\n";}
