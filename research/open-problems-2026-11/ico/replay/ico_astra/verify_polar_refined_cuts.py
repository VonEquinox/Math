"""All learned SAT cuts reconstructed using exact field cross-products and geometry, then emitted with the unmodified base cardinality formula for independent DRAT checking. First run cone_cover_sat.py 32 m refined (m=2 with deg1 for no occupancy)."""
import argparse,sys
from pathlib import Path
from refined_cnf import load,O,sub,sign,mul,here
import json
def main(sz,k,base,amount,source=None,cutfile=None,outpath=None):
 n=32;S=list(zip(*load(False)));R=json.loads((here/(source or 'full_vertex_cones32_4.json')).read_text())['positive']
 if not source:assert R==json.loads((here/f'full_vertex_cones32_{sz if sz!=2 else 4}.json').read_text())['positive']
 e=[(i,j)for i,r in enumerate(S)for j,s in enumerate(r)if s!=O];nn=len(R);fmt=Path(base+'.meta').read_text().splitlines();assert list(map(int,fmt[0].split()))==[nn,sz,len(e)]
 # Independently reconstruct exact variable ids. Base one-hot unary bits (R-major) then full sequential counter,
 # optional per-column occupancy counters, then per-cell multi counters over first two copies.
 def countVars(t,h):return sum(min(h,i+1)for i in range(t))
 last=sz*nn;last+=countVars(nn*sz,12)
 if k>1:
  for j in range(n):last+=countVars(sz*sum(c>>j&1 for r,c in R),sz)
 inv={};allowed=[]
 for t,((i,j),l)in enumerate(zip(e,fmt[1:])):
  J=[v for v,(r,c)in enumerate(R)if r>>i&c>>j&1];M=list(map(int,l.split()));cnt=M[1];assert J==M[2:2+cnt]
  last+=countVars(min(2,sz)*len(J),2);assert last==M[0];inv[last]=t;allowed.append(set(J))
 header,*clauses=Path(base+'.cnf').read_text().splitlines();ns,nc=map(int,header.split()[2:]);assert ns==last and nc==len(clauses)
 cuts=Path(cutfile or (here/f'polar_cone_refined{k}.cuts')).read_text().splitlines();assert len(cuts)==len(set(cuts))
 for l in cuts:
  x,y,z,o=map(int,l.split());assert o==0 and x<0 and (-x-1)%sz==0;r=(-x-1)//sz;a=inv[y];b=inv[z];assert r in allowed[a]&allowed[b];i,j=e[a];h,g=e[b];assert i!=h and j!=g and S[i][g]!=O and S[h][j]!=O and sign(sub(mul(S[i][j],S[h][g]),mul(S[i][g],S[h][j])))>0
 if amount:assert len(cuts)==amount
 f=Path(outpath or f'/tmp/ico_polar_ref{k}.cnf');f.write_text(f'p cnf {ns} {nc+len(cuts)}\n'+'\n'.join(clauses+cuts)+'\n');print('PASS exact independent private determinants and variable IDs:',len(cuts),'cuts;',ns,'variables,',nc+len(cuts),'clauses; flat CNF',f)
if __name__=='__main__':
 if sys.argv[1]=='pentapair':
  t=int(sys.argv[2]);s=f'polar_partial_gamma_0_{t}';main(2,1,'/tmp/ico_polar_exception_'+str(t),None,s+'.json',here/(s+'.cuts'),'/tmp/ico_polar_pairflat'+str(t)+'.cnf')
 else:
  k=int(sys.argv[1]);sz=max(2,k);main(sz,k,f'/tmp/ico_conecover32_{sz}',{4:3600,3:18338}.get(k))
