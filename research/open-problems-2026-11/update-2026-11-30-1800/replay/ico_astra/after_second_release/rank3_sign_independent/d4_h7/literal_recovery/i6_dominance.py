import argparse,hashlib,json
from collections import defaultdict,Counter
from pathlib import Path
a=argparse.ArgumentParser();a.add_argument('src');a.add_argument('dst');a.add_argument('--prior',type=int,default=6500);a.add_argument('--budget',type=int,default=52)
p=a.parse_args()
L=[]
for l in Path(p.src).read_text().splitlines():
 n,*v=map(int,l.split());assert n==len(v) and v==sorted(set(v))
 L.append(tuple(v))
assert len(L)==10428 and 0<=p.prior<=len(L)
Z=list(dict.fromkeys(L));b={w:sum(1<<v for v in w)for w in Z}
P=defaultdict(list)
S={}
for i,W in enumerate(L[:p.prior]):
 if W in S:continue
 S[W]=i
 for j in W:P[j].append(i)
R=[];M={};A=defaultdict(list);best=[]
for W in sorted(Z,key=lambda x:(-len(x),x)):
 B=b[W];j=min(W,key=lambda i:len(P[i]))
 k=next((i for i in P[j] if B&~b[L[i]]==0),None)
 if k is not None:M[W]=[0,k];continue
 t=min(W,key=lambda i:len(A[i]))
 h=next((i for i in A[t] if B&~b[R[i]]==0),None)
 if h is None:
  h=len(R);R.append(W)
  for i in W:A[i].append(h)
 M[W]=[1,h]
print('exact proven prefix',p.prior,'per-ID canonical',len(Z),'prior optional coverage distinct',sum(s==0 for s,t in M.values()),'maximal unknown',len(R),flush=True)
C=[];re={}
def tag(W):return tuple(v for v in W if v.bit_count()<=3 and v&1040!=1040 and v&544!=544)
G=defaultdict(list)
for i,W in enumerate(R):G[tag(W)].append(i)
for g,I in G.items():
 V=[]
 for i in I:
  W=R[i];B=b[W]
  opts=[((A|B).bit_count(),n)for n,(A,J)in enumerate(V)if (A|B).bit_count()<=p.budget]
  if not opts:V.append((B,[i]));continue
  _,j=min(opts);A,J=V[j];V[j]=(A|B,J+[i])
 for B,J in V:
  z=tuple(v for v in range(1,1<<11)if B>>v&1)
  k=len(C);C.append(z)
  for i in J:re[i]=k
U=sorted(range(len(C)),key=lambda j:(len(C[j]),C[j]));idx={j:i for i,j in enumerate(U)};O=[C[j]for j in U]
ids=[]
for W in L:
 h,k=M[W]
 if h:
  q=idx[re[k]];assert not(set(W)-set(O[q]));ids.append([1,q])
 else:
  assert k<p.prior and not(set(W)-set(L[k]));ids.append([0,k])
w=''.join(str(len(W))+' '+' '.join(map(str,W))+'\n' for W in O)
Path(p.dst).write_text(w)
meta={'prior':p.prior,'oldUniqueAfterCanon':len(Z),'remaining':len(O),'expansion':ids,'digest':hashlib.sha256(w.encode()).hexdigest(),'budget':p.budget}
Path(p.dst+'.cover.json').write_text(json.dumps(meta,separators=(',',':'))+'\n')
print('PASS all 10428 covered by old checked IDs or explicit new optional supersets',len(O),'new, hist',dict(sorted(Counter(len(W)for W in O).items())),meta['digest'])

