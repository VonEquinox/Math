"""Exhibit 10 product summands on the canonical half-slack, verify every entry exactly."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ico_mining'))
from verify_upper_12 import *
from refined_cnf import load

def main():
 B,C=393967375,72931325;ri=[i for i in range(32) if B>>i&1];cj=[j for j in range(30) if C>>j&1]
 r0,c0,_=fold_chain((0,)); r0,c0=set(r0),set(c0)
 g=next(g for g in sorted(G) if {g[i] for i in r0}==set(ri) and {g[32+j] for j in c0}==set(cj)); rows=[g[:32].index(i) for i in ri]; cols=[g[32:].index(j) for j in cj]
 _,_,f=fold_chain((0,1,2)); assert len(f)==12
 # The first two summands vanish identically on the selected first half.
 assert all(not any(a[u]!=O and b[v]!=O for u in rows for v in cols) for a,b in f[:2]);fs=[([mul(F[list(F)[s]][1],a[t]) for s,t in zip(ri,rows)],[b[t] for t in cols]) for a,b in f[2:]]
 S=load(True);assert all(sign(t)>=0 for a,b in fs for t in a+b)
 for i,r in enumerate(S):
  for j,t in enumerate(r):
   v=O
   for a,b in fs:v=add(v,mul(a[i],b[j]))
   assert t==v
 assert len(fs)==10;print('Verified 10 rank-one summands over Q(sqrt(5)) on all 340 entries.');return fs
if __name__=='__main__':main()
