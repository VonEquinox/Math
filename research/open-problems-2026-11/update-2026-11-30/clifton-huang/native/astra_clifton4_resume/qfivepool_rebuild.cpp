#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
#include <string>
#include <filesystem>
using namespace std;int P,Q,C,D,co[4096],lift[512],ng,pa[12][512],du[12][512],offsets[512],nb;int N=3309747;struct Mat{short b[4];};struct Pt{int masks[4],ps,v,qty,shift[4][512];};vector<Pt>info;int pid[512];inline int pc(int x){return __builtin_popcount(x);}int keyof(Mat z){int s=0,ms=0;for(int j=0;j<9&&s<4;j++){int k=s;while(k<4&&!(z.b[k]>>j&1))k++;if(k==4)continue;swap(z.b[s],z.b[k]);for(int l=0;l<4;l++)if(l!=s&&(z.b[l]>>j&1))z.b[l]^=z.b[s];ms|=1<<j;s++;}assert(s==4);Pt&a=info[pid[ms]];return offsets[ms]+a.shift[0][z.b[0]]+a.shift[1][z.b[1]]+a.shift[2][z.b[2]]+a.shift[3][z.b[3]];}
Mat get(int id){int lo=0,hi=info.size();while(lo+1<hi){int m=(hi+lo)/2;if(offsets[info[m].ps]<=id)lo=m;else hi=m;}auto&p=info[lo];int x=id-offsets[p.ps];Mat z={};int ct=0;for(int i=0;i<9;i++)if(p.ps>>i&1){int a=1<<i;for(int j=i+1;j<9;j++)if(!(p.ps>>j&1)){a|=(x&1)<<j;x>>=1;}z.b[ct++]=a;}assert(!x);return z;}
int main(int ac,char**av){assert(ac==6);P=stoi(av[1],0,16);Q=stoi(av[2],0,16);C=stoi(av[3],0,16);D=stoi(av[4],0,16);int W[]={0,P,Q,P^Q};fill(co,co+4096,-1);for(int w:W)co[w]=0;int n=1;for(int x=0;x<4096;x++)if(pc(x)%2==0&&co[x]<0){for(int t=0;t<n;t++){lift[t+n]=lift[t]^x;for(int w:W)co[lift[t+n]^w]=t+n;}n*=2;}assert(n==512);
 int last[16];fill(last,last+16,-1);for(int i=0;i<12;i++){int q=(P>>i&1)|((Q>>i&1)<<1)|((C>>i&1)<<2)|((D>>i&1)<<3),j=last[q];last[q]=i;if(j<0)continue;for(int t=0;t<512;t++){int x=lift[t];if(((x>>i)^(x>>j))&1)x^=(1<<i)|(1<<j);pa[ng][t]=co[x];}for(int v=0;v<512;v++){int b=0;for(int k=0;k<9;k++)b|=(pc(v&pa[ng][1<<k])%2)<<k;du[ng][v]=b;}ng++;}
 int tot=0;for(int ps=0;ps<512;ps++)if(pc(ps)==4){Pt p={};p.ps=ps;offsets[ps]=tot;pid[ps]=info.size();int ix=0,cnt=0;for(int i=0;i<9;i++)if(ps>>i&1){for(int j=i+1;j<9;j++)if(!(ps>>j&1)){for(int t=0;t<512;t++)p.shift[cnt][t]|=((t>>j)&1)<<ix;ix++;}cnt++;}p.v=ix;p.qty=1<<ix;tot+=p.qty;info.push_back(p);}assert(tot==N);vector<bool>vis(N);ofstream out(av[5],ios::binary);int no=0;long long sz=0;out.write((char*)&no,4);
 for(int x=0;x<N;x++)if(!vis[x]){auto seed=get(x);assert(keyof(seed)==x);vis[x]=true;vector<Mat>q={seed};for(int i=0;i<(int)q.size();i++){for(int g=0;g<ng;g++){Mat p;for(int j=0;j<4;j++)p.b[j]=du[g][q[i].b[j]];int ix=keyof(p);if(!vis[ix])vis[ix]=1,q.push_back(p);}}int c=0,os=q.size();sz+=os;no++;vector<unsigned short>arr;for(int u=0;u<512;u++){bool ok=true;for(int j=0;j<4;j++)if(pc(u&seed.b[j])&1)ok=false;if(!ok)continue;for(int w:W){int r=lift[u]^w;if(pc(r)==4||pc(r)==6)arr.push_back(r);}}c=arr.size();out.write((char*)&os,4);out.write((char*)&c,4);out.write((char*)arr.data(),2*c);}
 out.seekp(0);out.write((char*)&no,4);assert(sz==N);cerr<<"n="<<N<<" orbits="<<no<<" bytes="<<filesystem::file_size(av[5])<<endl;}
