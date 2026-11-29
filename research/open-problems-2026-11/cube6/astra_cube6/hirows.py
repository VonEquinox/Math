from switch import *
from symsearch import *
@lru_cache(None)
def choices(i,l):
 out=[]
 for tails in combinations_with_replacement([j for j in range(7) if j!=i],l):
  targets=Counter(tails)
  m=sum((v%2)<<edgeids[tuple(sorted([i,j]))] for j,v in targets.items());cols=[]
  for j in tails:
   b=tuple(1 if u==i else (4 if u==j else 0) for u in I);cols.append(B.index(b))
  out.append((m,tuple(cols)))
 return out
def assignments(o):
 l=o['n41'];beta=o['beta'];order=sorted(I,key=lambda i:(l[i],i));done=0;seen=0
 def rec(h,b,oldmask,co):
  if h==7:
   if b==0:yield co
   return
  i=order[h];need=oldmask&vertex[i]
  for m,vals in choices(i,l[i]):
   if (m^b)&need:continue
   yield from rec(h+1,b^m,oldmask|vertex[i],co+vals)
 yield from rec(0,beta,0,())
vertex=[sum(1<<j for j,(a,b) in enumerate(edges) if i==a or i==b) for i in I]
A5=[B.index(tuple(5 if u==i else 0 for u in I)) for i in I]
P32={(i,j):B.index(tuple(3 if u==i else 2 if u==j else 0 for u in I)) for i in I for j in I if i!=j}
P221={i:[B.index(tuple(1 if u==i else 2 if u in pair else 0 for u in I)) for pair in combinations(set(I)-{i},2)] for i in I}
def hiiter(k,id,raw,filter_quota=True):
 p=P[id][0];targetW=W@target(k,p);q=raw
 fixed=tuple(c for i,z in enumerate(q['n5']) for c in [A5[i]]*z)+tuple(P32[tuple(st)] for st in q['n32'])
 h221=[combinations_with_replacement(P221[i],n) for i,n in enumerate(q['n221']) if n]; 
 for zhi in product(*h221):
  fix=fixed+tuple(chain.from_iterable(zhi))
  ini=F[:,fix].sum(1) if fix else np.zeros(64,int)
  for tail in assignments(q):
   xW=ini+F[:,tail].sum(1) if tail else ini
   v=xW[P4]-targetW[P4]
   if np.min(v)<0 or np.any(v%8):continue
   D=v//8
   if filter_quota:
    # No type311 indexed forbidden pair (ij) can occur more often than the smallest D on the five containing triples. Modulo 3 parity.
    U=np.array([min(D[t] for t,R in enumerate(R3) if set(e)<=set(R)) for e in edges])
    if any(D[r]%3>sum(2*U[e] for e in triE[r]) for r in range(35)):continue
   yield tuple(sorted(fix+tail)),tuple(int(x) for x in D)
R3=[tuple(sorted(set(I)-set(T[qr]))) for qr in P4];triE=[[edgeids[e] for e in combinations(r,2)] for r in R3]
def canonicalcols(cols,perms):
 # perm views on B
 return min(tuple(sorted(g[j] for j in cols)) for g in perms)
def rebuild(k,id,limit=None):
 p=P[id][0];G=stab(p);cind={b:i for i,b in enumerate(B)};perms=[[cind[tuple(b[i] for i in g)] for b in B] for g in G]
 found={};nc=0
 ofile=path/f'hi-{k}-{id}.jsonl'
 fo=ofile.open('w');seen=set()
 for nr,line in enumerate(open(path/f'switch-{k}-{id}.jsonl')):
  raw=json.loads(line)
  # symmetry remove duplicate switching patterns before orientations and expensive 221 expansions
  def key(g):
   return (tuple(raw['n5'][g[i]] for i in I),tuple(sorted((g.index(a),g.index(b)) for a,b in raw['n32'])),tuple(raw['n41'][g[i]] for i in I),tuple(raw['n221'][g[i]] for i in I),sum(1<<edgeids[tuple(sorted([g.index(a),g.index(b)]))] for j,(a,b) in enumerate(edges) if raw['beta']>>j&1))
  canon=min(key(g) for g in G)
  if canon in seen:continue
  seen.add(canon)
  for cols,D in hiiter(k,id,raw):
   c=canonicalcols(cols,perms);nc+=1
   if c in found:continue
   found[c]=len(found)
   fo.write(json.dumps(list(c))+'\n');fo.flush()
   if limit and len(found)>=limit:break
  if limit and len(found)>=limit:break
 fo.close();print(id,'raw-sym',len(seen),'labeled-positive',nc,'full-high-orbits',len(found),flush=True)
if __name__=='__main__':
 import sys
 k=int(sys.argv[1]);ids=[int(z) for z in sys.argv[2:]]
 for id in ids:rebuild(k,id)
