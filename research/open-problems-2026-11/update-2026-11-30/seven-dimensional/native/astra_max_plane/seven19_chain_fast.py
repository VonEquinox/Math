"""Exact range index to accelerate the homologous eight-label grouping search; no additional logical pruning."""
from pathlib import Path
import sys
s=(Path(__file__).with_name('seven19_native_chain.cpp')).read_text()
s=s.replace('void run(int l,const Sel&s)',r'''struct Ix{vector<int>pos,ix;};map<tuple<int,int,int,int>,Ix>dict;
const Ix&idx(int l,int j,int q,int axis){auto key=make_tuple(l,j,q,axis);if(dict.count(key))return dict[key];auto&w=dict[key];auto&v=ops(l,j,q);int m=0;for(auto&o:v)m=max(m,o.inc[axis]);w.pos.assign(m+2,0);for(auto&o:v)w.pos[o.inc[axis]+1]++;partial_sum(w.pos.begin(),w.pos.end(),w.pos.begin());auto z=w.pos;w.ix.resize(v.size());for(int i=0;i<v.size();i++)w.ix[z[v[i].inc[axis]]++]=i;return w;}
void run(int l,const Sel&s)''')
s=s.replace('vector<int>cur(n);Sel sub;',r'''vector<vector<const Ix*>>rx(m);vector<const vector<Op>*>zs(m);for(int i=0;i<m;i++){auto[j,q]=ss[i];auto&ops0=ops(l,j,q);zs[i]=&ops0;if(ops0.size()>=8){for(int a:axis)rx[i].push_back(&idx(l,j,q,a));}}
vector<int>cur(n);Sel sub;''')
s=s.replace('for(auto&z:ops(l,j,q)){auto size=sub.size();',r'''auto&v=*zs[i];int best=v.size(),off=0;const Ix*ix=nullptr;int lower[128],upper[128];for(int x=0;x<n;x++){lower[x]=lo[x]-cur[x]-ma[i+1][x];upper[x]=hi[x]-cur[x]-mi[i+1][x];if(!rx[i].empty()){auto &r=*rx[i][x];int ll=max(0,lower[x]),hh=min(int(r.pos.size())-2,upper[x]);if(ll>hh)return;int aa=r.pos[ll],bb=r.pos[hh+1];if(aa==bb)return;if(bb-aa<best){best=bb-aa;off=aa;ix=&r;}}}
for(int z0=0;z0<best;z0++){auto&z=v[ix?ix->ix[off+z0]:z0];bool ok=true;for(int x=0;x<n;x++){int c=z.inc[axis[x]];if(c<lower[x]||c>upper[x]){ok=false;break;}}if(!ok)continue;auto size=sub.size();''')
assert 'const Ix*ix=nullptr' in s
Path(sys.argv[1]).write_text(s)
