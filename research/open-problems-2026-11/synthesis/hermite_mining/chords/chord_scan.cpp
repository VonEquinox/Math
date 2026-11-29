#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv) {
  vector<int> orders;
  for (int i=1;i<argc;++i) orders.push_back(atoi(argv[i]));
  if(orders.empty()) { for(int n=8;n<=180;++n) orders.push_back(n);
    for(int n : {189,192,196,198,200,204,210,216,224,230,240,252,270,280,300,315,336,360,378,390,420,480,504,540,600,630,720,840,1260,2520})orders.push_back(n); }
  double best=.5;
  for(int N:orders){
    vector<double> S(2*N+1);
    for(int i=-N;i<=N;++i) S[i+N]=sin(acos(-1.)*i/N);
    int h=floor(N*best+1e-9);
    struct Row {double t; int a,b;};
    vector<Row> rs;rs.reserve((h+1)*(h+1)/2);
    for(int d=1;d<=h;++d){
      rs.clear();
      for(int i=1;i<=h;++i) if(i!=d)
        for(int j=i+1;j<=h;++j) if(j!=d && d!=i+j && d+N!=i+j){
          double np=S[i+N]*S[j+N];
          double dp=np-S[i-d+N]*S[j-d+N];
          if(abs(dp)>1e-15)rs.push_back({np/dp,i,j});
        }
      sort(rs.begin(),rs.end(),[](Row a,Row b){return a.t<b.t;});
      for(int k=0;k+2<(int)rs.size();++k){
         int a=rs[k].a,b=rs[k].b,c=rs[k+1].a,e=rs[k+1].b,f=rs[k+2].a,g=rs[k+2].b;
         if(abs(rs[k+2].t-rs[k].t)>2e-11*(1+abs(rs[k].t))) continue;
         int y[]={0,d,a,b,c,e,f,g};sort(y,y+8);if(unique(y,y+8)!=y+8) continue;
         int u=y[7];
         if(u<=h&&(u/(double)N<best-1e-10)){best=u/(double)N;h=u;
            cout<<N<<" "<<u<<" "<<best<<" : "<<0<<","<<d<<" "<<a<<","<<b<<" "<<c<<","<<e<<" "<<f<<","<<g<<endl;}
      }
    }
  }
}
