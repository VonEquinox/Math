from pathlib import Path
s=Path('fast.cpp').read_text()
j=s.index('int solve(')
s=s[:j]+r'''
vector<array<unsigned char,63>>Y;vector<array<short,1400>>cost;vector<int>needlo,needhi;
void dirs(const map<int,vector<int>>&orb){set<array<unsigned char,63>>seen;vector<int>V;for(int v=1;v<128;v++)if(pc(v)<=3)V.push_back(v);auto add=[&](array<unsigned char,63>a){if(*max_element(a.begin(),a.end())&&*max_element(a.begin(),a.end())!=*min_element(a.begin(),a.end()))seen.insert(a);};
 for(int mask=1;mask<128;mask++){if(pc(mask)>3)continue;array<unsigned char,63>a{},f{},s{},t{};for(int j=0;j<63;j++){auto z=pc(V[j]&mask);a[j]=z%2;f[j]=z==1;s[j]=z==0;t[j]=z==2;}add(a);add(f);add(s);add(t);
  if(pc(mask)<=2)for(U l:L){auto a1=a,f1=f;for(int j=0;j<63;j++)if(!(l>>j&1))a1[j]=f1[j]=0;add(a1);add(f1);}}
 for(auto&[m,ids]:orb)if(m==ids[0]){array<unsigned char,63>a{};for(int j=0;j<63;j++)a[j]=(H[m]>>j)&1;add(a);}
 // Exact harmonic weight on all 21 projected five-cubes.
 for(int i=0;i<7;i++)for(int j=0;j<i;j++){array<unsigned char,63>a{};for(int k=0;k<63;k++)if(!((V[k]>>i^V[k]>>j)&1)){int n=pc(V[k])-((V[k]>>i)&1);n=min(n,6-n);a[k]=n==1?12:n==2?3:2;}add(a);}
 Y.assign(seen.begin(),seen.end());assert(Y.size()<1400);cost.resize(orb.rbegin()->first+1);for(auto&[id,op]:orb)for(int r=0;r<(int)Y.size();r++){int tot=0;for(U m=H[id];m;m&=m-1)tot+=Y[r][__builtin_ctzll(m)];cost[id][r]=tot;}
}
bool rich(vector<Gr>&gg,const vector<int>&sl){int R=Y.size();vector<int>lo(R),hi(R),rank(R);for(int r=0;r<R;r++){lo[r]=hi[r]=inner_product(Y[r].begin(),Y[r].end(),D.begin(),0);int a[64],b[64]={};fill(a,a+64,30);for(int i=0;i<63;i++)a[reg[i]]=min(a[reg[i]],(int)Y[r][i]),b[reg[i]]=max(b[reg[i]],(int)Y[r][i]);for(int l=0;l<sl.size();l++)lo[r]+=sl[l]*a[l],hi[r]+=sl[l]*b[l];rank[r]=r;}
 for(int it=0;it<3;it++){bool ch=false;vector<pair<double,int>>ggap;for(auto r:rank){int minv=0,maxv=0,spread=0;vector<int>mn(gg.size(),500),mx(gg.size(),0);for(int t=0;t<gg.size();t++){auto&b=gg[t];for(int j:b.a){int v=cost[j][r];mn[t]=min(mn[t],v);mx[t]=max(mx[t],v);}minv+=b.q*mn[t];maxv+=b.q*mx[t];spread=max(spread,mx[t]-mn[t]);}if(maxv<lo[r]||minv>hi[r])return false;
 int lower=maxv-lo[r],upper=hi[r]-minv;ggap.emplace_back(double(min(lower,upper))/(.1+spread),r);if(spread<=min(lower,upper))continue;
 for(int t=0;t<gg.size();t++){auto&b=gg[t];if(b.a.size()==1)continue;int n=b.a.size();b.a.erase(remove_if(b.a.begin(),b.a.end(),[&](int id){int v=cost[id][r];return v<mx[t]-lower||v>mn[t]+upper;}),b.a.end());if(b.a.empty())return false;ch|=b.a.size()<n;}}
 if(!ch)break;sort(ggap.begin(),ggap.end());rank.clear();for(int i=0;i<min(100,(int)ggap.size());i++)rank.push_back(ggap[i].second);}
 return true;
}
'''+s[j:]
s=s.replace('ifstream f(av[1]);ofstream out', 'dirs(orb);ifstream f(av[1]);ofstream out')
s=s.replace('int v=solve(gg);','int v=rich(gg,sl)?solve(gg):0;')
Path('rich.cpp').write_text(s)
