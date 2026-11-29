"""Exact sorted-child pruning: pick on the fly an already necessary scalar range."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/("pcap.cpp" if len(sys.argv)<3 else sys.argv[2])).read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
anchor="bool viable(int l,Nec const&sel,vector<int>&cm)"
ins=r"""struct IdRange{vector<int> start,ids;};map<tuple<int,int,int,int>,IdRange> IX;
const IdRange& indexof(int l,int j,int q,int axis){
 auto k=make_tuple(l,j,q,axis);auto it=IX.find(k);if(it!=IX.end())return it->second;
 auto&out=IX[k];auto&ops=options(l,j,q);int m=0;for(auto&o:ops)m=max(m,int(o.qv[axis]));
 out.start.assign(m+2,0);for(auto&o:ops)out.start[o.qv[axis]+1]++;
 partial_sum(out.start.begin(),out.start.end(),out.start.begin());
 auto at=out.start;out.ids.resize(ops.size());for(int i=0;i<ops.size();i++)out.ids[at[ops[i].qv[axis]]++]=i;
 return out;
}
"""
sub(anchor,ins+anchor)
sub("vector<int>v(n);int usage[64]={};Nec below;",r"""vector<vector<IdRange const*>> ind(s);
 vector<vector<Act>const*> ov(s);
 for(int t=0;t<s;t++){auto [j,q]=sel[rr[t]];auto&os=options(l,j,q);ov[t]=&os;
  if(os.size()>=9){for(int a:axis)ind[t].push_back(&indexof(l,j,q,a));}}
 vector<int>v(n);int usage[64]={};Nec below;""")
sub("for(auto &op:options(l,j,q)){checks[l]++;bool feasible=true;",r"""auto const&ops=*ov[t];int best=ops.size(),loi=0;IdRange const* selected=nullptr;
 if(!ind[t].empty()){for(int r=0;r<n;r++){int low=lo[r]-v[r]-sx[t+1][r],upp=hi[r]-v[r]-sn[t+1][r];
  auto*gr=ind[t][r];int m=gr->start.size()-2;if(upp<0||low>m)return;low=max(0,low);upp=min(m,upp);if(low>upp)return;
  int a=gr->start[low],b=gr->start[upp+1];if(a==b)return;
  if(b-a<best){best=b-a;loi=a;selected=gr;}}}
 for(int zz=0;zz<best;zz++){auto&op=ops[selected?selected->ids[loi+zz]:zz];checks[l]++;bool feasible=true;""")
Path(sys.argv[1]).write_text(s)

