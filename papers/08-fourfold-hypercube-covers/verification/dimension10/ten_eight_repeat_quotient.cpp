// Enumerate all sorted nonzero seven good parity covectors in the quotient (A,B,C,T).
#include<bits/stdc++.h>
using namespace std;int r,M,k,rr[8],w[32],out[32],ncode=0,score[8];long long cases=0;map<int,int>hist;int Fcount=0;int dpar(int x){return __builtin_parity((unsigned)x);}
void test(){int p=0;for(int i=0;i<7;i++)p^=rr[i];if(p>=8)return;for(int u=1;u<(1<<r);u++){bool good=false;for(int i=0;i<7;i++)if(dpar(rr[i]&(u<<3)))good=true;if(!good)return;}int gf=0,bf=0;
 for(int x=0;x<M;x++){w[x]=0;for(int i=0;i<7;i++)if(dpar(x&rr[i]))w[x]|=1<<i;int y=__builtin_popcount((unsigned)w[x]), A=x&1,B=x>>1&1,C=x>>2&1;int pc=y%2;int maxA=A?0:4;
 int maxB=B?0:2-pc,maxC=C?0:2-pc;
 if(y+maxA+maxB+maxC<4)return;
 if(y+maxA+maxB+maxC==4){gf|=w[x];if(maxA==4)bf|=1;if(maxB==2)bf|=2;if(maxC==2)bf|=4;}
 }
 if(__builtin_popcount((unsigned)gf)>(k==5?2:0)||__builtin_popcount((unsigned)bf)>(k==5?1:0))return;
 hist[p]++;cases++;{for(int i=0;i<7;i++)cout<<rr[i]<<' ';cout<<'\n';}
}
void rec(int j,int a){if(j==7){test();return;}for(int i=a;i<M;i++){rr[j]=i;rec(j+1,i);}}
int main(int argc,char**argv){r=atoi(argv[1]);k=7-r;M=1<<(r+3);rec(0,1);cerr<<"cases "<<cases<<' ';for(auto v:hist)cerr<<v.first<<':'<<v.second<<' ';cerr<<'\n';}
