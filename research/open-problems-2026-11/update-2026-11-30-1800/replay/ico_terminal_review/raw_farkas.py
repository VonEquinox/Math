"""Certificate discovery in the 192 raw source coordinates, exact checking in Q(phi)."""
import sys
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0,str(Path('ico_astra/after_second_release').resolve()))
from replay_common import *
s=(P/'t11_seven_physical_extra.py').read_text();exec(s[s.index('FULL='):s.index('C=Counter();live')])
D=json.loads((P/'t11_seven_physical_extra_candidates.json').read_text())
I=(Q(1),Q(0)); NEG=neg(I); evidence=[]
for q,f,k,TF,idx in D:
 J=list(bits(q));G,Rs,_,g=conj(q,f,k,TF)[idx];assert len(G)==6 and g is None
 variables=[(r,i)for r in range(32)for i in range(6)if Rs[i]>>r&1]
 m,tag,b=[],[],[]
 def add(row,rhs,label):
  if all(x==O for x in row):
   assert rhs==O,(q,f,k,label,rhs)
   return
  m.append(row);b.append(rhs);tag.append(label)
 for r in range(32):
  for j in range(len(J)):
   add([G[i][j]if rr==r else O for rr,i in variables],Smat[r][J[j]],['S',r,J[j]])
 for j in bits(FULL^f):
  for i in range(6):
   add([(Q(A[j][rr]),Q(0))if ii==i else O for rr,ii in variables],O,['A',j,i])
 M=np.array([[val(v)for v in u]for u in m]); bb=np.array([val(x)for x in b])
 C=np.concatenate([M,-M],axis=0)
 bt=np.concatenate([bb,-bb])
 lp=linprog(np.ones(2*len(m)), A_ub=-C.T,b_ub=np.zeros(len(variables)),A_eq=bt[None,:],b_eq=[-1],bounds=(0,None),method='highs')
 assert lp.success,(q,f,k,lp.message)
 co=lp.x[:len(m)]-lp.x[len(m):];active=np.flatnonzero(abs(co)>1e-8).tolist();z=np.flatnonzero(abs(co@M)<1e-8).tolist()
 E=[[*(b[i]for i in active),NEG]]+[[*(m[i][j]for i in active),O]for j in z]
 piv,R0=ref(E);assert len(active)not in piv
 # Active variables create a sparse basic feasible Farkas solution.
 assert len(piv)==len(active),(len(active),len(piv))
 sol=[R0[piv.index(i)][-1]for i in range(len(active))]
 assert sumq(mul(sol[t],b[i]) for t,i in enumerate(active))==NEG
 check=[sumq(mul(sol[t],m[i][j]) for t,i in enumerate(active))for j in range(len(variables))]
 assert all(sign(x)>=0 for x in check)
 def s(x):return [str(y)for y in x]
 cert={'q':q,'f':f,'carrier':k,'facet_masks':TF,'idx':idx,'coefficients':[[tag[i],s(v)]for i,v in zip(active,sol)],'support_variables':variables,'minimum_rhs':s(NEG),'positive_columns':sum(x!=O for x in check)}
 evidence.append(cert)
 print('PASS independently checked raw equality Farkas',q,f,k,'active rows',len(sol),'raw vars',len(variables),'positive columns',cert['positive_columns'],'rhs',NEG,flush=True)
Path('ico_terminal_review/raw_farkas.json').write_text(json.dumps(evidence,separators=(',',':'))+'\n')
