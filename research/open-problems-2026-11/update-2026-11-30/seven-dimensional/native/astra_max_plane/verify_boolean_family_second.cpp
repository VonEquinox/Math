#include <vector>
#include <queue>
#include <unordered_map>
#include <numeric>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <iostream>
using namespace std;using U=uint64_t;
static int bin(int n,int k){if(k<0||k>n)return 0;int b=1;for(int i=1;i<=k;i++)b=b*(n-i+1)/i;return b;}
static void rows(vector<U>&A,vector<int>&p,int i,int remain,int n){
 if(i==n){p[i]=remain;U t=0;for(int m=1;m<(1<<n);m++){int s=0;for(int j=0;j<n;j++)if(m>>j&1)s+=1-p[j+1];if(s==1)t|=U(1)<<(m-1);}A.push_back(t);return;}
 for(int x=0;x<=remain;x++){p[i]=x;rows(A,p,i+1,remain-x,n);}
}
static void test(int n){int N=n+1,E=n-1;vector<int>p(N);vector<U>A;rows(A,p,0,E,n);
 unordered_map<U,int> g;queue<U>que;U all=(U(1)<<((1<<n)-1))-1;que.push(all);g.emplace(all,0);
 int D=1;vector<int>w((1<<n)-1);for(int s=1;s<=n;s++)D=lcm(D,s*bin(n,s));for(int m=1;m<(1<<n);m++){int s=__builtin_popcount(unsigned(m));w[m-1]=D/(s*bin(n,s));}
 vector<int>h(A.size()+1,-1),h2(h);long long Ecount=0;
 while(!que.empty()){U t=que.front();que.pop();int d=g.find(t)->second,mass=0,c=0;for(U x=t;x;x&=x-1)mass+=w[__builtin_ctzll(x)];
  for(U s:A){U x=s&t;if(x==t)++c;else if(g.emplace(x,d+1).second)que.push(x);}
  for(int q=max(1,d);q<=c;++q){++Ecount;if(mass>h[q]){h2[q]=h[q];h[q]=mass;}else if(mass<h[q]&&mass>h2[q])h2[q]=mass;}
 }
 for(int q=1;q<=(int)A.size();q++){int k=0;while(bin(E+k,k)<q)k++;int M=k<=E?D*(n-k)/n:0,B=-1;
  if(k&&k<E){B=(q<=bin(E+k-1,k))?D*(n-1-k)/(n-1):D*(n-1-k)/n;}
  if(k==E&&E>=2){B=q<=2*bin(2*E-2,E-1)?D/(n*E):0;}
  if(h[q]!=M||h2[q]!=B){cerr<<"FAIL n="<<n<<" q="<<q<<" k="<<k<<" expect "<<M<<","<<B<<" got "<<h[q]<<","<<h2[q]<<'\n';abort();}
 }
 cout<<"n="<<n<<" unit rows="<<A.size()<<" distinct traces="<<g.size()<<" exact attainable (trace,q) pairs="<<Ecount<<"; first and second at all q PASS"<<endl;
}
int main(){for(int n=2;n<=6;n++)test(n);}
