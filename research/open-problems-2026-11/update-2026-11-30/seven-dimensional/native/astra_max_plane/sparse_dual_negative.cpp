// Completely independent separation oracle over nonzero NEGATIVE coefficients, not full positive deficit partitions.
// Exact signed 128-bit inner products; wrapper checks final rank and binomial common-denominator limits.
#include<bits/stdc++.h>
using namespace std;using I=long long;using J=__int128_t;
int N,r,m;long long countall;J wt[70],best;I C[70][70];
J K[68][35][34][18];I DP[35][34][18];int b[35];vector<int>winner;J byval[68]{};bool seen[68]{};vector<int>by[68];
J parse(string s){J n=0;for(char c:s)if(isdigit(c))n=10*n+c-'0';return s[0]=='-'?-n:n;}
string wr(J n){if(!n)return "0";if(n<0)return "-"+wr(-n);string s;for(;n;n/=10)s+=char('0'+(int)(n%10));reverse(s.begin(),s.end());return s;}
void rec(int h,int sum,int lo){int z=N-2-sum;if(sum+2>=r){J v=0;for(int a=0;a<=min(m-1,sum);a++)for(int j=0;j<=min(h,a/2);j++)if(DP[h][a][j])v+=(J)DP[h][a][j]*K[z][h][a][j];if(!countall||v>best){best=v;winner.assign(b,b+h);}int sz=2+sum;if(!seen[sz]||v>byval[sz]){seen[sz]=true;byval[sz]=v;by[sz].assign(b,b+h);}countall++;}
 for(int x=lo;x<=z;x++){b[h]=x;for(int i=0;i<m;i++)for(int j=0;j<=min(h+1,i/2);j++)DP[h+1][i][j]=DP[h][i][j]+(i>=x&&j>0?DP[h][i-x][j-1]:0);rec(h+1,sum+x,x);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);assert(N<=66&&r>=2);m=N/2;for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 for(int j=1;j<=m;j++){string s;cin>>s;wt[j]=parse(s);}
 for(int z=0;z<=N-2;z++)for(int h=0;h<=(N-2-z)/2;h++){int p=N-z-h;for(int a=0;a<m;a++)for(int j=0;j<=min(h,a/2);j++){int np=1+a-j;if(np<0||np>p)continue;J v=0;for(int t=a+1;t<=min(m,a+1+z);t++){int hit=t-1-a;v+=wt[t]*(J)C[z][hit];}K[z][h][a][j]=v*(J)C[p][np];}}
 DP[0][0][0]=1;rec(0,0,2);cout<<countall<<" "<<wr(best)<<"\n";cerr<<"argmax negative deficits:";for(int x:winner)cerr<<" "<<x;cerr<<"\n";if(ac>3)for(int z=0;z<=N;z++)if(seen[z]){cerr<<"p "<<z<<" "<<wr(byval[z]);for(int a:by[z])cerr<<" "<<a;cerr<<"\n";}}
