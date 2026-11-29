// 21 edge coordinates modulo the 7 labels' stars; normalize all six 0i entries and entry 12 to zero.
namespace QL{
using PJoint::C3;constexpr int S=2187,M=S*S,MAX=12;uint16_t sw[532][2][S];int arc[7][7],ends0[21][2];unsigned char dist[MAX+1][M];C3 col;int price=0,wide=0,remainD[50],remainE[50];long long ntest=0,pass=0;
int mod(int x){return(x%3+3)%3;}
int key(C3 z){int x[21],v[7];for(int e=0;e<21;e++)x[e]=((z.x>>e)&1)+2*((z.y>>e)&1);v[0]=mod(2*(x[arc[0][1]]+x[arc[0][2]]-x[arc[1][2]]));for(int i=1;i<7;i++)v[i]=mod(x[arc[0][i]]-v[0]);int r=0,idx=1;for(int e=0;e<21;e++){int i=ends0[e][0],j=ends0[e][1],s=mod(x[e]-v[i]-v[j]);if(!i||(i==1&&j==2)){assert(s==0);continue;}r+=s*idx;idx*=3;}assert(idx==M&&r<M);return r;}
void prepare(int id,C3 z){int v=key(z);for(int b=0;b<2;b++){int sh=v%S;v/=S;for(int x=0;x<S;x++){int xx=x,y=sh,out=0,t=1;while(t<S){out+=t*((xx%3+y%3)%3);xx/=3;y/=3;t*=3;}sw[id][b][x]=out;}}}
int mov(int q,int i){return sw[i][0][q%S]+S*sw[i][1][q/S];}
void coords(){int n=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){arc[i][j]=arc[j][i]=n;ends0[n][0]=i;ends0[n][1]=j;n++;}assert(n==21);for(int i=0;i<21;i++)prepare(i,{1u<<i,0});}
void generate(const char*file,int n){coords();std::fill(dist[0],dist[0]+M,255);std::vector<int> fifo(M);int f=0,l=1;fifo[0]=0;dist[0][0]=0;for(;f<l;f++){int v=fifo[f];for(int j=0;j<21;j++){int q=mov(v,j);if(dist[0][q]==255){dist[0][q]=dist[0][v]+1;fifo[l++]=q;}}}assert(l==M);std::ofstream out(file,std::ios::binary);out.write(reinterpret_cast<const char*>(dist[0]),M);for(int c=1;c<=n;c++){for(int v=0;v<M;v++){unsigned char mn=255;for(int j=0;j<21;j++)mn=std::min(mn,dist[c-1][mov(v,j)]);dist[c][v]=mn;}out.write(reinterpret_cast<const char*>(dist[c]),M);}assert(out);}
bool test(int q,int p,int n){assert(0<=n&&n<=MAX);int v=dist[n][q];return v<=p&&(p-v)%3==0;}
}
