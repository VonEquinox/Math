"""The one half-table column whose deletion permits a refined nine-cover. Try richer necessary conditions, test witnesses exactly."""
from refined_cnf import *
from augment_capacity import augment
import subprocess,re

def S0():return [r[1:] for r in load(True)] # first canonical column is original vertex 0

def savew():
 S=S0();js=json.loads((here/'half_delete'/'c0.json').read_text());base='/tmp/ico_axial9.cnf';N=encode(S,9,base,js['anchor']);q=(here/'axial_model.txt').read_text();assert 's SATISFIABLE' in q;vals={int(v) for line in q.splitlines() if line.startswith('v ') for v in line[2:].split() if int(v)>0};n,m=len(S),len(S[0]);rr=[(sum(1<<i for i in range(n) if N['a',i,k] in vals),sum(1<<j for j in range(m) if N['b',j,k] in vals)) for k in range(9)];assert len(set(rr))==9
 P={(i,j):[k for k,(a,b) in enumerate(rr) if a>>i&1 and b>>j&1] for i in range(n) for j in range(m)};assert all(bool(z)==(S[i][j]!=O) for (i,j),z in P.items());pairs=0
 for (i,j),(a,b) in combinations(P,2):
  if sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0:assert len(set(P[i,j]+P[a,b]))>=2;pairs+=1
 (here/'axial_deleted_nine_refined_cover.json').write_text(json.dumps({'rectangles':rr,'original_deleted_column':0,'shape':[n,m],'positive_det_pairs':pairs})+'\n');print('explicit exact RRCB=9 witness',rr,flush=True);return S,base,P
if __name__=='__main__':
 S,b,P=savew();augment(S,b,9,'/tmp/ico_axial9joint.cnf')
