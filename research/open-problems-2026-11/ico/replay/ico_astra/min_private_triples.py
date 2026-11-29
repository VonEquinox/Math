"""Exact H3 orbit catalogue for three distinct smallest-ring private cells in one label."""
from positive_orbits import *
from itertools import combinations
import collections

def main(save=True):
 A=orbs[0][2];idx={e:i for i,e in enumerate(A)};n=len(A);maps=[[idx[g[i],g[32+j]] for i,j in A] for g in sorted(G)];S=load(False)
 # normalise one chosen element via transitivity, then verify representative and actual orbit size.
 rem=set()
 for p,q,r in combinations(range(n),3):
  cells=[A[p],A[q],A[r]]
  if all(S[i][j]!=O for i,_ in cells for _,j in cells):rem.add((p,q,r))
 total=len(rem);orbrecs=[]
 while rem:
  a=rem.pop();orb={tuple(sorted(m[x] for x in a)) for m in maps};rem-=orb;P=[A[x] for x in min(orb)];rows=set(i for i,j in P);cols=set(j for i,j in P);ft='matching' if len(rows)==len(cols)==3 else f'{len(rows)}x{len(cols)}';
  L={(i,j) for i,j in P};F0=set(A);fc=set(L)
  # Multiplicative full closure from pairs of entries with equal cross product.
  while True:
   nf=set(fc)
   for (i,j),(a,b) in combinations(fc,2):
    if mul(S[i][j],S[a][b])==mul(S[i][b],S[a][j]):nf.add((i,b));nf.add((a,j))
   if fc==nf:break
   fc=nf
  orbrecs.append(dict(points=P,orbit_size=len(orb),type=ft,full_inferred=sorted(fc-L)))
 assert sum(z['orbit_size'] for z in orbrecs)==total;orbrecs.sort(key=lambda z:z['points']);status={'cells':len(A),'admissible_triples':total,'orbit_count':len(orbrecs),'types':dict(collections.Counter(z['type'] for z in orbrecs)),'forces_new':sum(bool(z['full_inferred']) for z in orbrecs),'cases':orbrecs};print({k:v for k,v in status.items() if k!='cases'},flush=True)
 if save:(here/'private_triple_orbits.json').write_text(json.dumps(status,separators=(',',':'))+'\n');return status
if __name__=='__main__':main()
