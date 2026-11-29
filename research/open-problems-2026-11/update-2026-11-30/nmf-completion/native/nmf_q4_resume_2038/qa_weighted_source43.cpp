// Joint row-block capacity; test standalone on true emitted unlabelled shapes.
#include <bits/stdc++.h>
using namespace std;long long killed[16]={},hits[16]={};int F[8][4]={{0,3,1,0},{0,3,2,1},{0,1,1,0},{0,8,2,1},{0,9,3,1},{0,8,1,0},{0,1,1,1},{0,1,0,0}};int pc(int z){return __builtin_popcount(z);}
bool run(const vector<int>&R,int Q,int h,int mode){
 int occ[16]={},S[12][12]={};for(int i=0;i<h;i++)for(int j=0;j<Q;j++)if(R[i]>>j&1)occ[j]|=1<<i;
 int need=0,A[12][12]={},ms[12]={};vector<vector<int>>cols(Q);for(int j=0;j<Q;j++)for(int v=occ[j];v;v&=v-1)cols[j].push_back(__builtin_ctz(v));
 for(int i=0;i<h;i++)for(int a=0;a<i;a++){int k=pc(R[i]&R[a]);int w=F[mode][min(3,k)];S[i][a]=S[a][i]=w;need+=2*w;for(int v=R[i]&R[a];v;v&=v-1){int j=__builtin_ctz(v);A[i][j]+=w;A[a][j]+=w;}}
 int cap=0;for(int i=0;i<h;i++)cap+=*max_element(A[i],A[i]+Q);
 for(int j=0;j<Q;j++){auto&V=cols[j];int m=V.size(),M=0;for(int z=1;z<(1<<m);z+=2){int c=0;for(int a=0;a<m;a++)for(int b=0;b<a;b++)if(((z>>a)^(z>>b))&1)c+=S[V[a]][V[b]];M=max(M,c);}cap+=M;}
 return cap<need;
}
int main(int argc,char**argv){int p=stoi(argv[1]),q=stoi(argv[2]),n=0;vector<int>R(p);while(cin>>R[0]){for(int i=1;i<p;i++)cin>>R[i];int f=0;for(int tr=0;tr<2;tr++){vector<int>C(q);for(int i=0;i<p;i++)for(int j=0;j<q;j++)C[j]|=(R[i]>>j&1)<<i;auto &N=tr?C:R;int h=N.size();if(h!=9)continue;for(int mode=0;mode<8;mode++)if(run(N,tr?p:q,h,mode)){f=1;hits[mode]++;}}killed[f]++;if(++n==1000)break;}cout<<n<<" any "<<killed[1]<<" modes";for(int u=0;u<8;u++)cout<<" "<<hits[u];cout<<'\n';}
