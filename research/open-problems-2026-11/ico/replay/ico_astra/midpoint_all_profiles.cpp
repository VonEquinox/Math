#include <cstdint>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;int main(int argc,char**argv){int E,m,T,n;scanf("%d%d%d%d",&E,&m,&T,&n);int I[1000],J[1000];for(int k=0;k<E;k++)scanf("%d%d",&I[k],&J[k]);vector<int> x(m),y(m),o(m);for(int j=0;j<m;j++)scanf("%d%d%d",&x[j],&y[j],&o[j]);FILE*f=fopen(argv[1],"wb");vector<unsigned char>buf(T);
for(int k=0;k<n;k++){unsigned a,b;scanf("%u%u",&a,&b);bool e[1000];for(int u=0;u<E;u++)e[u]=(a>>I[u])&(b>>J[u])&1;fill(buf.begin(),buf.end(),0);for(int u=0;u<m;u++)buf[o[u]]+=e[x[u]]|e[y[u]];fwrite(buf.data(),sizeof(unsigned char),T,f);}
fclose(f);}
