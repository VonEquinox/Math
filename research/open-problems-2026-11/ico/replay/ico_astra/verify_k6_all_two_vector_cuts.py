"""Exact sharp gap: on twelve actual regular-P native coordinate indices, every pair of arbitrary K6 cuts is jointly feasible with one strictly positive amplitude vector and full three-dimensional value on each cut. More generally every family of cuts is feasible iff its restrictions to the active K4 span <=2 cut dimensions. Three independent cuts force every planar amplitude zero. Includes a finite rational positive witness for every feasible family modulo its span, not just numerical LP or separate signs."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from pathlib import Path
from math import lcm
import json
p=Path(__file__).resolve().parent;E=[tuple(z)for z in json.load((p/'ten_nine/k6Native.json').open())['edge']];ar={(0,1):(1,0),(0,2):(0,1),(1,2):(2,3),(0,3):(-1,-1),(1,3):(-1,-3),(2,3):(20,41)};edge=list(ar);V=list(ar.values());valid=[]
for i in(0,1,2):assert(i,4)in E and(4,i)in E
Pdim=2
# Represent K4 restriction by signs of nodes 0..2 relative to node3. Changing cut to its complement negates the entire equation and has no effect. Antipodal transverse edge-pair (i,4),(4,i) have identical +e3 capacities, hence weights (1,1) solve ALL cuts simultaneously, whatever the planar solution.
Z=[[((c>>u&1)-(c>>v&1))*q[j]for(u,v),q in zip(edge,V)]for c in range(1,8)for j in range(2)];J=[[c>>j&1 for j in range(3)]for c in range(1,8)]
def rref(a,cc=None):
 m=[list(map(F,row))for row in a];r=0;pv=[];n=cc if cc is not None else len(m[0])if m else 0
 for k in range(n):
  t=next((j for j in range(r,len(m))if m[j][k]),None)
  if t is None:continue
  m[r],m[t]=m[t],m[r];v=m[r][k];m[r]=[e/v for e in m[r]]
  for j in range(len(m)):
   if j!=r and m[j][k]:
    b=m[j][k];m[j]=[u-b*v for u,v in zip(m[j],m[r])]
  r+=1;pv.append(k)
 return m,pv

def positive(R):
 # z=1+x, x>=0: solve A x=−A1. A nonempty feasible nonnegative conic system admits <=rank(A) positive x by conic Caratheodory; every stored candidate is checked directly.
 rhs=[-sum(q)for q in R];rk=len(rref(R)[1]);
 for k in range(rk+1):
  for s in combinations(range(6),k):
   u,piv=rref([[r0[j]for j in s]+[b]for r0,b in zip(R,rhs)],k)
   if len(piv)!=k or any(x[-1]for x in u[k:]):continue
   w=[F(1)]*6
   for j in range(k):w[s[j]]+=u[j][-1]
   if min(w)<1:continue
   assert all(sum(t*a for t,a in zip(v,w))==0 for v in R);return w
 return None

def main():
 complete=[z for z in Z];assert len(rref(complete)[1])==6;tab={};ct=Counter();worst=0;proof={};orders=Counter()
 for fam in range(128):
  ps=[j for j in range(7)if fam>>j&1];q,k=rref([J[j]for j in ps],3);key=tuple(tuple(z)for z in q[:len(k)]);rank=len(k);rows=[Z[2*j+l]for j in ps for l in range(2)];
  if key not in tab:
   nodeRank=len(rref(rows,6)[1]);w=positive(rows)if rank<3 else None;assert (w is not None)==(rank<=2)
   if rank==3:assert nodeRank==6
   tab[key]=w;orders[rank]+=1
  w=tab[key];assert (w is None)==(rank==3)
  if w is not None:
   assert all(a>0 for a in w)and all(sum(t*a for t,a in zip(v,w))==0 for v in rows);den=lcm(*(a.denominator for a in w));iv=[int(v*den)for v in w];worst=max(worst,max(iv));proof[str(fam)]=iv
  ct[rank]+=1
 # All nontrivial K6 cuts may use nodes 4,5 in arbitrary ways; check each of 31 and every unordered pair with an explicit SAME positive 12-vector for both, not just inherited span rank rhetoric.
 E12=edge+[(i,4)for i in(0,1,2)]+[(4,i)for i in(0,1,2)];N12=[(*v,0)for v in V]+[(0,0,1)]*6
 for c,d in combinations(range(1,32),2):
  mask=lambda z:(z&7)^(7 if z>>3&1 else 0);fc=mask(c);fd=mask(d);f=sum(1<<(j-1)for j in{fc,fd}if j);w=proof[str(f)]+[1]*6
  for z in (c,d):assert all(sum(am*((z>>u&1)-(z>>v&1))*n[k]for am,(u,v),n in zip(w,E12,N12))==0 for k in range(3))
 dest=p/'ten_nine/K6_CUTS_TWO_POSITIVE.json';dest.write_text(json.dumps(proof,separators=(',',':')));print('PASS 12 actual original native row IDs', [E.index(e)for e in E12],'; every one of C(31,2)=465 pairs of K6 cut equations has an explicitly verified SAME strictly positive 12-vector on BOTH full-vector equations. All 128 K4-restricted cut families feasible iff cut-space rank<=2; counts',dict(sorted(ct.items())),'span classes',dict(sorted(orders.items())),'largest stored integral amplitude',worst,'three singleton cuts already force six planar amplitudes zero. Fixed physical toy system, not a width11 candidate.')
if __name__=='__main__':main()
