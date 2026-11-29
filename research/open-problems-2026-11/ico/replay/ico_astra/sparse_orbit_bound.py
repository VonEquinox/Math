"""Unrestricted exact refined-cover subrelaxation using only selected determinant-pair geometric orbits. DRAT still required for any UNSAT claim."""
from ordinary_candidates import *
from reflection_search import G
from residual_screen import div
def cnf(edges,out):
 s='/tmp/ico_sparse_pair_pre.cnf';Z=ordinary(s);idx={e:i for i,e in enumerate(E)};allpairs=set();h=Path(s).read_bytes().split(b'\n',1);nm,n=map(int,h[0].split()[2:]);cs=[]
 for e,f in edges:
  i,j=e;a,b=f;q=div(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j]));assert sign(sub(q,(1,0)))>0;orb={tuple(sorted((idx[g[i],g[32+j]],idx[g[a],g[32+b]]))) for g in G};print('orbit',e,f,len(orb),'required diagonal/cross ratio',q,flush=True);allpairs|=orb
 for x,y in sorted(allpairs):
  for l in range(11):cs.append(tuple(z for k in range(11)if k!=l for z in (Z[x][k],Z[y][k])))
 with open(out,'wb')as f:f.write(f'p cnf {nm} {n+len(cs)}\n'.encode());f.write(h[1]);f.writelines((' '.join(map(str,v))+' 0\n').encode()for v in cs)
 print('dedup pairs',len(allpairs),'total clauses',n+len(cs),flush=True)
if __name__=='__main__':cnf([[(0,1),(24,2)]],sys.argv[1])
