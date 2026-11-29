"""Each normalized real supplier of a common rank-two kernel line is calibrated on its 9 target faces and has genuinely nonzero defect on the omitted one. Check all source-graph assignments surviving alternating native Farkas signs: enumerate actual Γ for the one omitted face. A node's column cover is conservatively the union of all possible compatible ray supports; if every compatible ray is calibrated even on the omitted face, the node cannot have the prescribed nonzero true defect. A receiving fixed row must be covered coordinatewise by the selected pair alone, because its K-positive ray is extreme."""
from native_graph_k5_cal1_signed import *
from collections import Counter
G=int(sys.argv[1])if len(sys.argv)>1 else 511;E=1023^G;s=values(E);rays=list(s);groups=[{q for q,v in s.items()if any(a!=O for a in v[2*j:2*j+2])}for j in range(E.bit_count())];fx=fixed;Z0=[SS[i]for i in fx];full=(1<<30)-1;A0={};tot=Counter();LEFT=[]
for z in (t/('cal2NineCycleSources.log'if G==511 else'cal2EightCycleSources.log')).open():
 q=z.split()
 if not q or q[0]!='assignment':continue
 n,m,*edges=map(int,q[1:]);assert len(edges)==n*m;N=n+m;inc=[[]for _ in range(N)]
 for e,i in enumerate(edges):
  if i>=0:inc[e//m].append(i);inc[n+e%m].append(i)
 if not all(inc):raise ValueError()
 cp=[];lost=False
 for js in inc:
  ms=full
  for j in js:ms&=Z0[j]
  if ms not in A0:
   r=[q for q in rays if not q&~ms];y=0
   for q in r:y|=q
   A0[ms]=y,all(u.intersection(r)for u in groups)
  y,nn=A0[ms];cp.append(y)
  if not nn:lost=True
 if lost:tot['requires zero defect node']+=1;continue
 if any(Z0[i]&~(cp[e//m]|cp[n+e%m])for e,i in enumerate(edges)if i>=0):tot['positive true cell unavailable']+=1;continue
 tot['open']+=1;LEFT.append((n,m,edges))
print('actual 9-face one-direction graph assignment necessary true defect pruning',dict(tot),len(s),list(map(len,groups)),flush=True);(t/('cal2/remaining'+str(G)+'.json')).write_text(json.dumps(LEFT))
