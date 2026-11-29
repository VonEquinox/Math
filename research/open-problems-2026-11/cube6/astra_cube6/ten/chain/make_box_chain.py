"""SSE2/scalar exact full-box precheck before materializing a candidate weak composition. No extra mathematical cut."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/(sys.argv[2]if len(sys.argv)>2 else "indexed.cpp")).read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("#include <bits/stdc++.h>","#include <bits/stdc++.h>\n#ifdef __SSE2__\n#include <emmintrin.h>\n#endif")
sub("struct Act{vector","array<vector<int>,6> axcache;struct Act{alignas(16) array<short,32>fast{};vector")
sub("const vector<Act>&options(",r"""void fastinit(){for(int l=0;l<6;l++){auto&o=L[l];auto&nx=L[l+1];for(auto&vv:o.kid){if(vv.size()==1)continue;assert(vv.size()==2);int a=vv[0],b=vv[1];if(pc(nx.P[b])<pc(nx.P[a]))swap(a,b);axcache[l].push_back(a);}assert(axcache[l].size()<=32);}}
struct Box{alignas(16) array<short,32>low{},up{};int chunks;
 bool hit(const Act &a)const{
#ifdef __SSE2__
  for(int i=0;i<chunks;i++){auto x=_mm_load_si128((const __m128i*)(a.fast.data()+8*i));auto l=_mm_load_si128((const __m128i*)(low.data()+8*i));auto h=_mm_load_si128((const __m128i*)(up.data()+8*i));if(_mm_movemask_epi8(_mm_or_si128(_mm_cmpgt_epi16(l,x),_mm_cmpgt_epi16(x,h))))return false;}return true;
#else
  for(int j=0;j<8*chunks;j++)if(a.fast[j]<low[j]||a.fast[j]>up[j])return false;return true;
#endif
 }};
const vector<Act>&options(""")
sub("arr.push_back(op);return;}","for(int z=0;z<axcache[l].size();z++)op.fast[z]=op.qv[axcache[l][z]];arr.push_back(op);return;}")
sub("for(int r=0;r<n;r++)if(v[r]+sn[t][r]>hi[r]||v[r]+sx[t][r]<lo[r])return;", "if(t==0)for(int r=0;r<n;r++)if(v[r]+sn[t][r]>hi[r]||v[r]+sx[t][r]<lo[r])return;")
sub("for(int zz=0;zz<best;zz++){auto&op=", """Box box;box.chunks=(n+7)/8;for(int r=0;r<n;r++){int a=lo[r]-v[r]-sx[t+1][r],b=hi[r]-v[r]-sn[t+1][r];assert(abs(a)<10000&&abs(b)<10000);box.low[r]=a;box.up[r]=b;}
 for(int zz=0;zz<best;zz++){auto&op=""")
sub("checks[l]++;bool feasible=true;","checks[l]++;if(!box.hit(op))continue;bool feasible=true;")
s=s.replace("v[r]+=op.qv[axis[r]]","v[r]+=op.fast[r]").replace("v[r]-=op.qv[axis[r]]","v[r]-=op.fast[r]")
sub("setup();cout<<g", "setup();fastinit();cout<<g")
Path(sys.argv[1]).write_text(s)

