#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
using namespace std;using W=array<signed char,120>;using B=array<unsigned char,30>;using O=array<int,10>;int ix[10][10][10];vector<array<int,3>>T3;int sgn(int x){return(x>0)-(x<0);}int dd(const W&w,int a,int b,int c){int t=ix[a][b][c];return !t?0:(t>0?1:-1)*w[abs(t)-1];}void key(){int k=0;for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int c=b+1;c<10;c++){k++;array<int,3>z{a,b,c};T3.push_back(z);do{ix[z[0]][z[1]][z[2]]=k*((((z[0]>z[1])+(z[1]>z[2])+(z[0]>z[2]))%2)?-1:1);}while(next_permutation(z.begin(),z.end()));}}
B pack(const W&w){B z{};for(int i=0;i<120;i++)z[i/4]|=(w[i]+1)<<(2*(i%4));return z;}W unpack(const B&z){W w;for(int i=0;i<120;i++)w[i]=((z[i/4]>>(2*(i%4)))&3)-1;return w;}
B canon(const W&w){B ans;ans.fill(255);bool found=false;for(int mode=0;mode<2&&!found;mode++)for(int f=0;f<10;f++)for(int e=0;e<10;e++){if(f==e||!mode&&f||mode&&(!f||!e))continue;bool ok=true;for(int i=0;i<10;i++)if(i!=f&&i!=e&&!dd(w,f,e,i))ok=false;if(!ok)continue;found=true;for(int s:{1,-1}){O p;p[0]=0;int j=1;if(f)p[j++]=f;if(e)p[j++]=e;int base=j;for(int i=1;i<10;i++)if(i!=e&&i!=f)p[j++]=i;assert(j==10);sort(p.begin()+base,p.end(),[&](int i,int j){if(i==j)return false;int a=s*dd(w,f,e,i),b=s*dd(w,f,e,j);assert(a&&b);if(a!=b)return a>b;int t=dd(w,f,i,j);if(t)return s*t>0;int u=dd(w,e,i,j);assert(u);return s*u>0;});W z;int x=0;for(auto t:T3)z[x++]=s*dd(w,p[t[0]],p[t[1]],p[t[2]]);ans=min(ans,pack(z));}}assert(found);return ans;}
void native(const B&b,int id,ostream&f){W w=unpack(b);int V[11]={0,0,1,2,3,4,5,6,7,8,9};auto d=[&](int i,int j,int k){return dd(w,V[i],V[j],V[k]);};vector<array<int,3>>C;int h=0,n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)if(V[i]!=V[j]&&!d(i,j,k)){int P=0,N=0;for(int a=0;a<11;a++){int v=d(i,j,a);if(v>0)P|=1<<a;if(v<0)N|=1<<a;}assert(P&&N);int a=__builtin_ctz(P|N),u=d(a,j,k),v=d(a,k,i),z=d(a,i,j);int m=(1<<i)|(1<<j)|(1<<k);if(u*v>0&&v*z>0){C.push_back({m,min(P,N),max(P,N)});h++;n++;}else C.push_back({m,-1,-1});}
for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)for(int l=k+1;l<11;l++){int a=d(j,k,l),b=-d(i,k,l),c=d(i,j,l),e=-d(i,j,k);if(a*b>0&&b*c>0&&c*e>0){C.push_back({(1<<i)|(1<<j)|(1<<k)|(1<<l),0,0});n++;}}assert((h==11||h==12)&&n>=30);f<<id<<" "<<h<<" "<<n<<" "<<C.size();for(auto c:C)for(auto x:c)f<<" "<<x;f<<"\n";}
int main(int ac,char**av){assert(ac>=4);key();set<B>all,tmp;long long read=0;for(int i=3;i<ac;i++){ifstream f(av[i],ios::binary);assert(f);B z;while(f.read((char*)z.data(),30)){all.insert(canon(unpack(z)));read++;}assert(f.gcount()==0);}ofstream f(av[1],ios::binary),g(av[2]);int id=0;for(auto z:all){f.write((const char*)z.data(),30);native(z,id++,g);}cout<<"PASS original true charts observed "<<read<<" under rooted two-point flags equal ordered/global-sign chirotope, classes "<<all.size()<<endl;}
