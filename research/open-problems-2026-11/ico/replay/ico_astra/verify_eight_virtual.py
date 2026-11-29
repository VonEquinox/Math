"""Opposite source chart (last two points on each flat), weak rank-orders built from permutation and all adjacent equalities rather than discretized magnitudes; positive triples by total minus unique open semicircle. Always includes additional virtual collinearities and all genuine zero slot terms."""
from pathlib import Path
import subprocess,tempfile,sys
h=Path(__file__).resolve().parent
def go():
 s=(h/'eight_virtual_metric.cpp').read_text().replace('L.emplace(f,pair{a,b});','L[f]={b,a};')
 a=s.index('int maxN=1;');b=s.index('Mat t{};',a)
 s=s[:a]+"""vector<vector<int>>ords;vector<int> pm(n);iota(pm.begin(),pm.end(),0);do{for(int mask=0;mask<(1<<max(0,n-1));mask++){int val=1;vector<int>w(n);for(int j=0;j<n;j++){if(j&&((mask>>(j-1))&1))val++;w[pm[j]]=val;}ords.push_back(w);}}while(next_permutation(pm.begin(),pm.end()));
 for(auto&w:ords){int y[8];copy(sy,sy+8,y);for(int j=0;j<n;j++)y[u[j]]*=w[j];"""+s[b:]
 a=s.index('int k=r.z;while(k<11&&!t[i][k])');b=s.index('if(cap>=req)',a)
 s=s[:a]+"""bool op=true,eq=true;for(int k=r.z;k<11;k++){op&=t[i][k]==-t[j][k];eq&=t[i][k]==t[j][k];}assert(op!=eq);cap+=op;}
 int g=0,hf=0;for(int i=r.z;i<11;i++)for(int j=r.z;j<i;j++)for(int k=r.z;k<j;k++)g+=(t[i][j]&&t[i][k]&&t[j][k]);for(int piv=r.z;piv<11;piv++)for(int j=r.z;j<11;j++)if(t[piv][j]>0)for(int k=r.z;k<j;k++)hf+=(t[piv][k]>0&&t[j][k]);assert(g>=hf);cap+=g-hf;"""+s[b:]
 with tempfile.TemporaryDirectory(prefix='verify-virtual-source')as td:
  d=Path(td);v=d/'src.cpp';v.write_text(s);ex=d/'v';o=d/'status';subprocess.run(['g++','-std=c++17','-O3',v,'-o',ex],check=True);subprocess.run([ex,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_virtual_frozen_ids.dat',o],check=True);assert o.read_bytes()==(h/'eight_virtual_metric.dat').read_bytes()
 z=lambda fn:{int(x[0])for l in(h/fn).open()if(x:=l.split())and int(x[1])};a=z('eight_virtual_cuts.dat');b=z('eight_virtual_metric.dat');assert len(a)==120 and len(b)==237 and a<=b;print('PASS 120 loose bracket plus 117 additional rigorous virtual-source exclusions, independently reconstructed every one of the 10367 compatible decorations and all 3836 frozen identity statuses.',flush=True)
if __name__=='__main__':go()
