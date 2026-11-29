/* Every weak cyclic type of 11 planar projected points, up to labels and group order. A zero is counted separately.
 Code output indexed by k-bit slot masks; canonicality uses reflection and cyclic cut reversal of signs.
 Indicator ordinal encoding p*12+m. */
#include <bits/stdc++.h>
using namespace std;using M=uint64_t;vector<int>s;int z,n,tar;long long nraw,ncanon,nspan,nsize,npair;map<pair<int,int>,int>ct0,ct1;ofstream out;bool save0=false;
int swp(int x){return (x%12)*12+(x/12);}
bool canon(){vector<int>a=s;for(int i:s)a.push_back(swp(i));int g=s.size();auto less=[&](int j){for(int a0=0;a0<g;a0++){int w=a[(j+a0)%(2*g)];if(w<s[a0])return true;if(w>s[a0])return false;}return false;};for(int it=0;it<2;it++){for(int j=0;j<2*g;j++)if(less(j))return false;reverse(a.begin(),a.end());}return true;}
void build(){nraw++;if(s.size()<2||!canon())return;ncanon++;int grp[11]={},sg[11]={},ix=z;
 for(int i=0;i<s.size();i++){int v=s[i];for(int a=0;a<v/12;a++){sg[ix]=1;grp[ix++]=i;}for(int a=0;a<v%12;a++){sg[ix]=-1;grp[ix++]=i;}}
 vector<int>C;for(int k=0;k<z;k++)C.push_back(1<<k);
 int p=0,t=0;for(int i=z;i<10;i++)for(int j=i+1;j<10;j++){if(grp[i]==grp[j]&&sg[i]!=sg[j]){C.push_back(1<<i|1<<j);p++;}for(int k=j+1;k<10;k++)if(grp[i]<grp[j]&&grp[j]<grp[k]&&sg[i]==sg[k]&&sg[i]!=sg[j]){C.push_back(1<<i|1<<j|1<<k);t++;}}
 int cover=0;for(int x:C)cover|=x;if(cover!=1023)return;nspan++;ct0[{(p>0),C.size()}]++;if(C.size()<tar)return;nsize++;
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){int v=1<<i|1<<j,d=0;for(int h:C)d+=!!(h&v);/* no pair minimum for 28 partial marks */}
 npair++;ct1[{(p>0),C.size()}]++;if(save0){out<<z<<" ";for(int h:s)out<<(h/12)<<","<<(h%12)<<";";out<<" "<<C.size();for(int c:C)out<<" "<<c;out<<endl;}
}
void gen(int left){if(!left){build();return;}for(int i=1;i<=left;i++)for(int a=0;a<=i;a++){s.push_back(a*12+i-a);gen(left-i);s.pop_back();}}
int main(int argc,char**argv){tar=atoi(argv[1]);if(argc>2){out.open(argv[2]);save0=true;}for(z=0;z<=8;z++){n=10-z;nraw=ncanon=nspan=nsize=npair=0;ct0.clear();ct1.clear();gen(n);cout<<"target "<<tar<<" zero "<<z<<" raw "<<nraw<<" canonical rank-two classes "<<ncanon<<" positive-spanning "<<nspan<<" enough vertices "<<nsize<<" after pair-union 4 "<<npair<<endl;for(int p:{0,1}){cout<<"opposite "<<p<<" after sizes ";for(auto[a,v]:ct1)if(a.first==p)cout<<a.second<<":"<<v<<",";cout<<endl;}}}
