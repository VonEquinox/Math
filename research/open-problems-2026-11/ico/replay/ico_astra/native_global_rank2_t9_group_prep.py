from native_graph_disconnected_k2_types import *
from native_global_balance_joint_exact import Gp,S,perm
from itertools import combinations
T0=[a for a in range(1,4096)if sum(s&a==a for s in S)>=2];iT={a:i for i,a in enumerate(T0)};G=[[iT[perm(a,r)]for a in T0]for c,r in Gp];todo=set(combinations(range(62),2));rep=[]
while todo:
 ac=min(todo);o={tuple(sorted(g[i]for i in ac))for g in G};assert o<=todo;todo-=o;rep.append((*ac,len(o)))
print('true width9 #two calibrated base choices',sum(x[-1]for x in rep),'physical classes',len(rep),flush=True)
f=T/'globalRank2t9group.dat';f.write_text(' '.join(map(str,S))+'\n'+' '.join(map(str,T0))+'\n'+str(len(rep))+'\n'+'\n'.join(' '.join(map(str,w))for w in rep)+'\n')
