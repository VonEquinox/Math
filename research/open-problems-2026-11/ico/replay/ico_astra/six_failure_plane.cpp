#include <bits/stdc++.h>
using namespace std;int main(){int m,n;cin>>m;vector<array<int,6>>M(m);for(auto &u:M)for(int &s:u)cin>>s;cin>>n;map<int,int>tot,passes,wt;map<int,long long>sc;vector<vector<int>>surv;
 while(n--){int orb,rank;array<int,6>D;array<unsigned,6>rows;array<unsigned,64>R;cin>>orb>>rank;for(int &x:D)cin>>x;for(unsigned &x:rows)cin>>x;for(unsigned &x:R)cin>>x;assert(cin);
  int kept=0;for(int ci=0;ci<m;ci++){auto u=M[ci];array<int,6>p={0,1,2,3,4,5};do{array<int,6>marks{};for(int t=0;t<6;t++)for(int s=u[t];s;s&=s-1)marks[__builtin_ctz(s)]|=1<<p[t];bool good=true;
    for(int t=0;t<6;t++){unsigned g=0;for(int s=u[t];s;s&=s-1)g|=R[marks[__builtin_ctz(s)]];if(rows[p[t]]&~g){good=false;break;}}
    if(good){kept++;sc[rank]++;cout<<"EMBED "<<rank<<" ";for(int x:D)cout<<x<<" ";for(int t=0;t<6;t++)cout<<u[t]<<":"<<p[t]<<" ";cout<<"\n";}
   }while(next_permutation(p.begin(),p.end()));}
  tot[rank]++;if(kept){passes[rank]++;wt[rank]+=orb;cout<<"PASS SUPPORT (undecided) rank "<<rank<<" orbit "<<orb<<" D ";for(int x:D)cout<<x<<" ";cout<<"labelled embeddings "<<kept<<"\n";}
 }
 for(auto [r,q]:tot)cout<<"stress rank "<<r<<" all "<<q<<" rank-one-residual support survivors "<<passes[r]<<" raw "<<wt[r]<<" embeddings "<<sc[r]<<"\n";
}
