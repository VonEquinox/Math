from collections import Counter
import sys
P,Q,C=15,63,0x82c
def span(S):
 V={0}
 for x in S:
  if x not in V:V|={y^x for y in V}
 return V
A=Counter();K=Counter()
for ln in open(sys.argv[1]):
 i,m,e,k,*a=map(int,ln.split());assert e==5
 B,R=a[:12-e],a[12-e:]
 if P not in [x&P for x in B]:continue
 sg=tuple(sorted(((x&P).bit_count(),(x&(P^Q)).bit_count(),(x&(4095^Q)).bit_count())for x in B))
 case=0
 if (0,2,1) in sg and (4,0,0) in sg:case=1
 if (0,2,0) in sg and (4,0,0) in sg and (0,0,2) in sg:case=2
 if not case:continue
 A[case]+=m
 W=span([P,Q,*R]);assert len(W)==128
 U=W|{v^C for v in W};g=0
 for u in U:
  if u.bit_count()==2:g|=u
 t=12-g.bit_count()
 if C not in W and t>=4:continue
 if C in W:
  # Only type-A can have the central C in its old physical graph, per parity.
  assert case==1 and t==5
  # On any minimal dark word the true row in the second group D+f fixes
  # D, while switching the first group toggles its own inner pair e.
  # If C's P-pair is in F other than e, varying both groups may still force
  # both C by independent active variables. Do not remove here.
 K[(case,int(C in W),t)]+=m
 print(i,m,e,k,*B,*R)
print('four-active groups type upper counts:',dict(A),'retained by C/exact support',dict(K),file=sys.stderr)
