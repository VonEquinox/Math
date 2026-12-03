#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; int HIT[128*128*128]; int lam[12],invlam[128],pos[12][128],neg[12][128],lens[12]; vector<array<int,4>>seeds; array<int,8>S; set<array<int,8>> finalall; long long cnt,hi,aaa,bbb; int sbeg=0,sendd=100000; bool independent=false; const int P=1009;
inline int key(int x,int y,int z){return (x<<14)|(y<<7)|z;}
void addt(const array<int,4>&t,int r){for(int i=0;i<4;i++){vector<int>v;for(int j=0;j<4;j++)if(i!=j)v.push_back(t[j]^t[i]);sort(v.begin(),v.end());do{HIT[key(v[0],v[1],v[2])]|=r;}while(next_permutation(v.begin(),v.end()));}}
inline void addmod3(unsigned &ap,unsigned&an,unsigned bp,unsigned bn){unsigned az=~(ap|an),bz=~(bp|bn);unsigned np=(az&bp)|(ap&bz)|(an&bn), nn=(az&bn)|(an&bz)|(ap&bp);ap=np;an=nn;}
int rk3(int r,int cap){unsigned pp[32]={},qq[32]={};int rk=0;
 for(int u:S){unsigned p=pos[r][u],q=neg[r][u];while(p|q){int i=__builtin_ctz(p|q);
   if(!pp[i]){if(!(p>>i&1))swap(p,q);pp[i]=p;qq[i]=q;rk++;break;}
   if(p>>i&1)addmod3(p,q,qq[i],pp[i]);else addmod3(p,q,pp[i],qq[i]);
 }if(rk>cap)return rk;}return rk;}
int mods[1009]; int rk1009(int r,int cap){int base[32][32]={};int rk=0;
 for(int u:S){int a[32]={};for(int i=0;i<lens[r];i++)a[i]=(pos[r][u]>>i&1)?1:1008;
  for(int i=0;i<lens[r];i++)if(a[i]){
   if(!base[i][i]){int z=mods[a[i]];for(int j=i;j<lens[r];j++)base[i][j]=a[j]*z%1009;rk++;break;}
   int z=a[i];for(int j=i;j<lens[r];j++)a[j]=(a[j]-z*base[i][j]%1009+1009)%1009;
  }if(rk>cap)return rk;
 }return rk;}
bool leaf(int hmask){
 int cuts=0;for(int i=0;i<8;i++)for(int j=0;j<i;j++)cuts|=invlam[S[i]^S[j]];
 // Typically the rows for which no 48-plane can work give fastest rejection.
 for(int phase=0;phase<2;phase++)for(int r=0;r<12;r++)if(((hmask>>r)&1)==phase){
  int cap=7;if((independent?rk1009(r,cap):rk3(r,cap))>cap)return false;
 }aaa++;
 for(int r=0;r<12;r++){int cap=7;if(rk1009(r,cap)>cap)return false;}bbb++;
 auto a=S;sort(a.begin(),a.end());if(finalall.insert(a).second){for(int x:a)cout<<x<<" ";cout<<"\n";}return true;
}
void dfs(int n,int beg,int hm,int fm,int sx,U lo,U up){for(int a=beg;a<128;a++){
 if((a<64?lo:up)>>(a&63)&1)continue;
 bool ok=1;for(int i=0;i<n;i++)if(invlam[a^S[i]]){ok=0;break;}if(!ok)continue;
 S[n]=a;int h=hm,f=fm;for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){h|=HIT[key(a^S[i],a^S[j],a^S[k])];f|=invlam[a^S[i]^S[j]^S[k]];}
 if(n==7){cnt++;int A=__builtin_popcount((unsigned)h),F=__builtin_popcount((unsigned)f),E=__builtin_popcount((unsigned)invlam[sx^a]);
 if(16*A-8*F-5*E>=28){hi++;leaf(h);}continue;}
 U l=lo,u=up;for(U z=lo;z;z&=z-1){int y=__builtin_ctzll(z)^a;if(y<64)l|=1ull<<y;else u|=1ull<<(y-64);}for(U z=up;z;z&=z-1){int y=(64+__builtin_ctzll(z))^a;if(y<64)l|=1ull<<y;else u|=1ull<<(y-64);}dfs(n+1,a+1,h,f,sx^a,l,u);
}}
int main(int argc,char**argv){if(argc>1)sbeg=atoi(argv[1]);if(argc>2)sendd=atoi(argv[2]);if(argc>3)independent=true;for(int i=1;i<1009;i++)for(int j=1;j<1009;j++)if(i*j%1009==1)mods[i]=j;
 for(int r=0;r<12;r++){cin>>lam[r];invlam[lam[r]]|=1<<r;}
 for(int r=0;r<12;r++){cin>>lens[r];for(int j=0,q;j<lens[r];j++){cin>>q;for(int v=0;v<128;v++)if(__builtin_parity((unsigned)(q&v)))neg[r][v]|=1u<<j;else pos[r][v]|=1u<<j;}}
 int count;cin>>count;for(int i=0;i<count;i++){array<int,4>t;int r,g;for(int&x:t)cin>>x;cin>>r;addt(t,r);}cin>>count;seeds.resize(count);for(auto&t:seeds)for(int&x:t)cin>>x;
 time_t z=time(0);for(int it=sbeg;it<min(sendd,(int)seeds.size());it++){auto s=seeds[it];for(int i=0;i<4;i++)S[i]=s[i];U l=0,u=0;for(int a=0;a<16;a++){int v=0;for(int i=0;i<4;i++)if(a>>i&1)v^=s[i];if(v<64)l|=1ull<<v;else u|=1ull<<(v-64);}
 int hm=HIT[key(s[1],s[2],s[3])];int sx=s[1]^s[2]^s[3];dfs(4,1,hm,invlam[sx],sx,l,u);cerr<<it<<" cmp "<<cnt<<" high "<<hi<<" gf3 "<<aaa<<" both "<<bbb<<" unique "<<finalall.size()<<" time "<<time(0)-z<<"\n";}
}
