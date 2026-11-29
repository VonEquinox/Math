"""Generate exact variant that also propagates seven universal native Phi budgets, independent of choosing a special center."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'cover_box9.cpp').read_text()
j=s.index('struct Box{');s=s[:j]+'''using T7=array<int,7>;unordered_map<U,T7> ell;T7 ellLo,ellHi;bool jointsUp=true;
'''+s[j:];s=s.replace('vector<U>cols;U must=', 'vector<U>cols;T7 low,hi;map<pair<int,int>,int> bound;U must=')
s=s.replace('for(U x:cols)must&=x,may|=x;', '''low.fill(100);hi.fill(-100);for(U x:cols){must&=x;may|=x;auto &z=ell.at(x);for(int i=0;i<7;i++)low[i]=min(low[i],z[i]),hi[i]=max(hi[i],z[i]);}''')
i=s.index('void visit(');s=s[:i]+'''
int unarytrim(int I,int i,int val,bool upper){int key=upper?val:100+val;auto &B=BB[I];auto it=B.bound.find({i,key});if(it!=B.bound.end())return it->second;
 vector<U>rr;for(U a:B.cols)if(upper?ell.at(a)[i]<=val:ell.at(a)[i]>=val)rr.push_back(a);if(rr.empty())return -1;assert(rr.size()<B.cols.size());int out=BB.size();BB.emplace_back(rr);B.bound[{i,key}]=out;return out;}
'''+s[i:]
s=s.replace('if(!cap)nodes++;int pivot=', '''if(!cap)nodes++;
 T7 mb{},Mx{};for(auto[id,n]:g)for(int i=0;i<7;i++)mb[i]+=n*BB[id].low[i],Mx[i]+=n*BB[id].hi[i];
 for(int i=0;i<7;i++)if(mb[i]>ellHi[i]||Mx[i]<ellLo[i])return;
 for(int i=0;i<7;i++)for(int z=0;z<(int)g.size();z++){auto[id,n]=g[z];int a=BB[id].low[i],b=BB[id].hi[i];if(a==b)continue;
   int up=a+ellHi[i]-mb[i],lo=b+ellLo[i]-Mx[i];if(up<b||lo>a){auto group=g;int fresh=unarytrim(id,i,up<b?up:lo,up<b);if(fresh>=0){group[z].first=fresh;visit(group);}return;}}
 int pivot=''')
s=s.replace('assert(orig==set<U>(A[j].begin(),A[j].end()));','''assert(orig==set<U>(A[j].begin(),A[j].end()));int iv[128];for(int i=0;i<63;i++)iv[V[i]]=i;for(U a:A[j]){T7 e;for(int i=0;i<7;i++){int u=1<<i,c=5*(int)((a>>iv[u])&1);for(int k=0;k<7;k++)if(k!=i)c+=((a>>iv[1<<k])&1)+((a>>iv[(1<<k)|u])&1);e[i]=10-c;}ell[a]=e;}''')
s=s.replace('sat=open=false;nodes=0;visit(gg);','''int iv[128];for(int x=0;x<63;x++)iv[V[x]]=x;for(int i=0;i<7;i++){int a=1<<i,h=10*tot-5*L[iv[a]];for(int k=0;k<7;k++)if(k!=i)h-=L[iv[1<<k]]+L[iv[a|(1<<k)]];ellHi[i]=h-lev[0];ellLo[i]=ellHi[i]-lev[1]-(a==u||a==v?0:4*lev[0]);}
 sat=open=false;nodes=0;visit(gg);''')
(p/'joint_box9.cpp').write_text(s)
