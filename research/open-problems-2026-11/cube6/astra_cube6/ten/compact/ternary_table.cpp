// Shortest total number of nonnegative labelled triple-errors, tracked in every residue modulo3.
// State (syndrome in F3^15,length mod3); positive generator is one triple point. Dense 43,046,721 states.
#include <bits/stdc++.h>
using namespace std; const int B=243,N=B*B*B;
int pa(int x,int y){int out=0,w=1;for(int i=0;i<5;i++){out+=(x%3+y%3)%3*w;x/=3;y/=3;w*=3;}return out;}
alignas(64) int mp[3][B][35];
int main(int ac,char**av){int c[35];for(int&x:c){if(!(cin>>x))return 1;}
 for(int j=0;j<35;j++)for(int i=0,k=1;i<3;i++,k*=B){int u=(c[j]/k)%B;for(int t=0;t<B;t++)mp[i][t][j]=pa(t,u)*k;}
 vector<unsigned char>dist(3*N,255);vector<int>cur={0},nxt;dist[0]=0;long long total=1;
 for(int d=0;!cur.empty();d++){int nn=(d+1)%3;auto *a=&dist[nn*N];nxt.clear();nxt.reserve(min<long long>(N,cur.size()*15));
   for(int v:cur){auto*x=mp[0][v%B];auto*y=mp[1][(v/B)%B];auto*z=mp[2][v/(B*B)];for(int i=0;i<35;i++){int w=x[i]+y[i]+z[i];if(a[w]!=255)continue;a[w]=d+1;nxt.push_back(w);}}
   cout<<d<<" minimal length count "<<cur.size()<<" complete "<<total<<endl;total+=nxt.size();cur.swap(nxt);
 }
 assert(total==3LL*N);
 int hist[64]={},hi=0,mxall=0;for(int i=0;i<N;i++){int a=dist[i],b=dist[i+N],c=dist[i+2*N];hist[min({a,b,c})]++;hi=max(hi,min({a,b,c}));mxall=max(mxall,max({a,b,c}));}
 cout<<"ordinary asymmetric covering radius "<<hi<<" maximum over specified residues "<<mxall<<" distribution";for(int j=0;j<=hi;j++)cout<<" "<<hist[j];cout<<endl;
 if(ac>1){ofstream f(av[1],ios::binary);f.write((char*)dist.data(),dist.size());}
}
