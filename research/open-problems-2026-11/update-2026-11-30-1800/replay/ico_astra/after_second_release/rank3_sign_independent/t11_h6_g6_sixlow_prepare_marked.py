#!/usr/bin/env python3
import argparse,itertools,json,glob,hashlib
p=argparse.ArgumentParser()
for q in ('roles','marks','out'):p.add_argument(q)
a=p.parse_args();key=lambda x:(x['m'],tuple(x['T']),tuple(x['D']),tuple(x['special']),tuple(x['mode']))
M={}
for f in glob.glob(a.marks):
 for x in map(json.loads,open(f)):
  if x.get('status')=='open':M[key(x)]=x
R={key(x):x for x in map(json.loads,open(a.roles)) if 'T'in x and key(x) in M}
T=list(itertools.combinations(range(6),3));L=[]
for k,x in M.items():
 b=R[k];m=b['m'];free=[i for i,u in enumerate(b['D']) if u==m]
 Z={tuple(map(tuple,Q)):V for Q,V in x['marks']}
 for Q,S in sorted(Z.items()):
  q=Q
  for p in itertools.permutations(free):
   f=dict(zip(free,p));u=tuple(sorted((j,T.index(tuple(sorted(f.get(i,i) for i in T[k])))) for j,k in Q))
   if u in Z and u<q:q=u
  if q!=Q:continue
  z=[0xffffffff]*11
  for h,e,Z0,r in S:
   z=[a&b for a,b in zip(z,Z0)]
  L.append(dict(b,five=Q,states=S,baseZ=b['Z'],Z=z[:6],ext=z[6:]))
L.sort(key=lambda x:(key(x),x['five']))
for i,q in enumerate(L):q['cid']=i
s=json.dumps(L,separators=(',',':'))
open(a.out,'w').write(s+'\n')
print(json.dumps(dict(marked=sum(len(x['marks']) for x in M.values()),canonical=len(L),roles=len(M),states=sum(len(r['states'])for r in L),digest=hashlib.sha256(s.encode()).hexdigest())))
