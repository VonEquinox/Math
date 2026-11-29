"""All 3 genuine calibrated source-support types modulo actual physical H3.
Pairs created by rank-two transport may have only a single compatible target:
replace each such type by its full native four-set for a safe support bound."""
from native_graph_disconnected_k2_types import *
from native_global_balance_joint_exact import Gp,S,perm
from functools import reduce
T0=[a for a in range(1,4096)if sum(s&a==a for s in S)>=2];assert len(T0)==62
allc=T0+S;assert len(set(allc))==92
# Distinct support type list (with duplicate sources add extra arbitrary types).
iT={a:i for i,a in enumerate(T0)};G=[[iT[perm(a,r)]for a in T0]for c,r in Gp]
todo=set(combinations(range(62),3));rep=[]
while todo:
 ac=min(todo);o={tuple(sorted(g[i]for i in ac))for g in G};assert o<=todo;todo-=o;rep.append((*ac,len(o)))
print('real shape triples',sum(s[-1] for s in rep),'certified symmetry classes',len(rep),flush=True)
f=T/'globalRank2t8group.dat';f.write_text(' '.join(map(str,S))+'\n'+' '.join(map(str,allc))+'\n'+str(len(rep))+'\n'+'\n'.join(' '.join(map(str,r))for r in rep)+'\n')
