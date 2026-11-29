"""Use only rigorous exclusions (all genuinely failed ≥10 and each prior complete NONE); write disjoint new shards. Never count OPEN or partial as solved."""
from pathlib import Path
from collections import Counter
import sys
h=Path(__file__).resolve().parent
def main(m):
 D={int(a[0]):(int(a[4]),int(a[5]))for l in (h/'seven_reduced_30.dat').read_text().splitlines()if(a:=l.split())};assert len(D)==9717
 S={int(t[0].split('_')[1])for f in [*h.glob('seven_geometry_*.log'),*h.glob('seven_joint_geo_*.log'),*h.glob('seven_ten_geo_*.log')]for l in f.read_text().splitlines()if(t:=l.split())and t[-1]=='NONE'}
 S|={i for i,(n,q)in D.items()if q<=9};R={};hdr=None
 for f in Path('/tmp').glob('ico_7s_*_*.dat'):
  L=f.read_text().splitlines();k=3+int(L[2]);hdr=L[:k];i=k+1
  for _ in range(int(L[k])):
   a=L[i].split();gid=int(a[0][7:]);N=int(a[1]);e=i+3+int(a[2+N])
   if gid not in S:R[gid]=L[i:e]
   i=e
  assert i==len(L)
 assert set(R)==set(D)-S;ids=sorted(R,key=lambda i:(D[i][0],D[i][1],i),reverse=True)
 for j in range(m):
  W=ids[j::m];Path(f'/tmp/ico_7ten_{j}.dat').write_text('\n'.join(hdr+[str(len(W))]+[l for i in W for l in R[i]])+'\n')
 print('signed true rank/circuit census',len(D),'already complete or q9 analytic',len(S),'remaining',len(R),'by N',dict(Counter(D[i][0]for i in R)),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
