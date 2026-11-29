"""Fourier parity / congruence pruning inside a split. Only integral necessary restrictions.
Pass generated output filename; optional input defaults to priced.cpp."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/(sys.argv[2]if len(sys.argv)>2 else "priced.cpp")).read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("struct Act{vector", "struct Act{U odd=0;vector")
sub("arr.push_back(op);return;}","""op.odd=0;for(int u=0;u<op.qv.size();u++)if(op.qv[u]&1)op.odd|=1ull<<u;
    arr.push_back(op);return;}""")
sub("void run(int l,Nec const&sel)","""struct XSpan{array<U,64>b{};int n=0;void ins(U v){while(v){int a=__builtin_ctzll(v);if(b[a])v^=b[a];else{b[a]=v;n++;return;}}}
 bool in(U v)const{while(v){int a=__builtin_ctzll(v);if(!b[a])return false;v^=b[a];}return true;}};
long long xorStop=0,divStop=0;
void run(int l,Nec const&sel)""")
sub("vector<vector<int>>sn(s+1,vector<int>(n)),sx=sn;","""vector<vector<int>>sn(s+1,vector<int>(n)),sx=sn,gd=sn;
 U active=0,want=0;for(int r=0;r<n;r++)if(lo[r]==hi[r]){active|=1ull<<axis[r];if(lo[r]&1)want|=1ull<<axis[r];}
 vector<XSpan>xs(s+1);vector<U>bias(s+1);""")
sub("sx[t]=sx[t+1];auto [j,q]", "sx[t]=sx[t+1];gd[t]=gd[t+1];xs[t]=xs[t+1];bias[t]=bias[t+1];auto [j,q]")
sub("auto&ch=o.b[j].child;for(int r=0;r<n;r++){int mi=63,ma=-1;","""auto&ch=o.b[j].child;if(active){U ref=0;int num=0;for(int k:ch){U sig=0;for(U w=active;w;w&=w-1){int a=__builtin_ctzll(w);if(nx.b[k].qt[a]&1)sig|=1ull<<a;}if(!num++){ref=sig;if(q&1)bias[t]^=sig;}else xs[t].ins(ref^sig);}}
 for(int r=0;r<n;r++){int mi=63,ma=-1;""")
sub("sn[t][r]+=q*mi;sx[t][r]+=q*ma;","""if(gd[t][r]!=1)for(int k:ch)gd[t][r]=gcd(gd[t][r],nx.b[k].qt[axis[r]]-mi);sn[t][r]+=q*mi;sx[t][r]+=q*ma;""")
sub("int usage[64]={};Nec below;", "int usage[64]={};U part=0;int nr=pc(active);Nec below;")
sub("for(int r=0;r<n;r++)if(v[r]+sn[t][r]>hi[r]||v[r]+sx[t][r]<lo[r])return;","""for(int r=0;r<n;r++){int a=v[r]+sn[t][r],b=v[r]+sx[t][r];if(a>hi[r]||b<lo[r])return;
 int mod=gd[t][r];if(mod>1&&hi[r]-lo[r]<mod-1){int lower=max(a,lo[r]),upper=min(b,hi[r]);if(a+((lower-a+mod-1)/mod)*mod>upper){divStop++;return;}}}
 if(t<s&&xs[t].n<nr&&!xs[t].in((want^part^bias[t])&active)){xorStop++;return;}""")
sub("rec(rec,t+1);for(int r=0;r<n;r++)v[r]-=op.qv[axis[r]];", "part^=op.odd;rec(rec,t+1);part^=op.odd;for(int r=0;r<n;r++)v[r]-=op.qv[axis[r]];")
sub('" parity-cap-prunes "<<parStopped','" xor-stops "<<xorStop<<" div-stops "<<divStop<<" parity-cap-prunes "<<parStopped')
Path(sys.argv[1]).write_text(s)

