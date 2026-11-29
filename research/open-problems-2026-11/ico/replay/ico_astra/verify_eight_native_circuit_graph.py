"""Independently recover projected rank-two source atoms using augmented actual-circuit membership for side signs and absence of a strict semicircle instead of cycling orientations, then compare for every interval-parent native circuit: both endpoint groupings as partitions on named original circuits (not arbitrary ordering of intermediate atoms)."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
h=Path(__file__).resolve().parent
def run():
 s=(h/'eight_native_circuit_grid.cpp').read_text().replace('vector<int>cc,orig;for(int i=0;i<N;i++){int x;f>>x;orig.push_back(x);','bool truec[2048]{};vector<int>cc,orig;for(int i=0;i<N;i++){int x;f>>x;orig.push_back(x);truec[x]=1;')
 a=s.index('vector<pair<int,int>>ic;int cap=0,dt');b=s.index('assert(cap==z[0]+z[1]+z[2]);',a)
 s=s[:a]+'''vector<pair<int,int>>ic;int cap=0,dt[11][11]{},z[3]{};auto hit=[&](int m){int si=2;if(truec[m])si=0;else for(int i=0;i<11;i++)if(g[i]==ax){int b=(truec[m|(1<<i)]?-1:1)*sg[i];if(si!=2)assert(si==b);si=b;}assert(si>=-1&&si<=1);z[1+si]++;cap++;ic.emplace_back(m,si);};
 for(int i=10;i>=0;i--)if(g[i]<0||g[i]==ax){int si=g[i]<0?0:sg[i];z[1+si]++;cap++;ic.emplace_back(1<<i,si);}
 for(int i=0;i<11;i++)if(g[i]>=0)for(int j=0;j<11;j++)if(g[j]>=0)dt[i][j]=q[ax][g[i]][g[j]]*sg[i]*sg[j];
 for(int i=0;i<11;i++)for(int j=0;j<i;j++)if(g[i]>=0&&g[j]>=0&&g[i]!=ax&&g[j]!=ax&&!dt[i][j]){bool same=true,opp=true;for(int k=0;k<11;k++){same&=dt[i][k]==dt[j][k];opp&=dt[i][k]==-dt[j][k];}assert(same!=opp);if(opp)hit((1<<i)|(1<<j));}
 for(int i=0;i<11;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){if(!dt[i][j]||!dt[i][k]||!dt[j][k])continue;if((dt[i][j]>0&&dt[i][k]>0)||(dt[j][i]>0&&dt[j][k]>0)||(dt[k][i]>0&&dt[k][j]>0))continue;hit((1<<i)|(1<<j)|(1<<k));}
 '''+s[b:]
 def cols(rs):
  t=list(map(int,rs.split()));p,z,q=t[:3];A=[set()for _ in range(p)];B=[set()for _ in range(q)];Z=set()
  for i,(a,b)in enumerate(zip(t[3::2],t[4::2])):
   if a<0:Z.add(i)
   else:A[a].add(i);B[b].add(i)
  assert len(Z)==z;return p,q,z,sorted(tuple(sorted(c))for c in A),sorted(tuple(sorted(c))for c in B),Z
 with TemporaryDirectory()as td:
  t=Path(td);src=t/'check.cpp';src.write_text(s);e=t/'g';subprocess.run(['g++','-O3','-std=c++17',src,'-o',e],check=True);f=t/'alt.dat';subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_grid_focus_ids.dat',f],check=True)
  a=iter((h/'eight_native_circuit_grid.dat').open());b=iter(f.open());nr=0
  for x in a:
   assert x==next(b);nr+=1
   for _ in range(8):assert cols(next(a))==cols(next(b))
  assert next(b,None)==None;print('PASS all source-shore incidence partitions for signed',nr,'rows and',8*nr,'physical axes exactly match independent projected semicircle and original augmented-circuit side reconstruction',flush=True)
if __name__=='__main__':run()
