"""Refine a full-star global type histogram into the exact six affine Hamming
layer subtype census. This assumes no symmetric unknown solution; only integer
counts of columns of each affinely labelled layer signature. Every subgroup
can be used with arbitrary multiplicity.
"""
import itertools,numpy as np,sys,collections
src,out=sys.argv[1:3];R=np.fromfile('nonedge.bin','<u8');V=[u for u in range(1,128) if u.bit_count()<=3];L=np.stack([[(u.bit_count() if not u&1 else 7-u.bit_count())==l for u in V] for l in range(1,7)],axis=1).astype(np.int32);I=np.stack([(R>>i)&1 for i in range(63)],axis=1).astype(np.int32)@L
G=[list(map(int,l.split())) for l in open('six7.graphs')];star=4;edges=list(itertools.combinations(range(7),2));assert {edges[i] for i in range(21) if G[star][1]>>i&1}=={(0,j) for j in range(1,7)};D=np.array(G[star][5:])@L;assert list(D)==[36,75,80,45,12,1]
field=collections.defaultdict(set);aa=[]
for l in open(src):
 a=list(map(int,l.split()));g,o,n=a[:3]
 if g!=star: continue
 j=3+3*n;groups=[]
 for k in range(n):
  t,q,s=a[3+3*k:6+3*k];js=a[j:j+s];j+=s;sp={}
  for id in js:
   z=tuple(I[id]);sp.setdefault(z,[]).append(id);field[t].add(z)
  groups.append((t,q,sp))
 aa.append((o,groups))
ccodes={s:j for j,s in enumerate(sorted((t,z) for t,ss in field.items() for z in ss))};memo={};fp=open(out,'w');book=open(out+'.ledger','w');nok=0;ni=0
for o,G in aa:
 opts=[]
 for t,q,sp in G:
  z=list(sp);key=(q,tuple(z));
  if key not in memo:
   ar=[];al=[]
   for v in itertools.combinations_with_replacement(range(len(z)),q):
    ct=collections.Counter(v);al.append(ct);ar.append(sum((np.array(z[j])*h for j,h in ct.items()),np.zeros(6,dtype=np.int32)))
   memo[key]=np.array(ar),al
  ar,al=memo[key];opts.append((len(ar),t,sp,z,ar,al))
 opts.sort(key=lambda w:w[0]);up=np.zeros((len(opts)+1,6),np.int32)
 for k in range(len(opts)-1,-1,-1):up[k]=up[k+1]+opts[k][4].max(0)
 sub=0
 def dfs(k,rem,sel):
  global sub,nok,ni
  if (rem>up[k]).any():return
  if k==len(opts):
   b=[star,nok,len(sel)];ss=[]
   for t,z,h,js in sel:b.extend([ccodes[t,z],h,len(js)]);ss.extend(js)
   print(*b,*ss,file=fp);print(nok,o,*(int(x) for x in -rem),file=book);nok+=1;sub+=1;return
  _,t,sp,z,ar,al=opts[k];good=np.flatnonzero((ar+up[k+1]>=rem).all(axis=1));
  for j in good:dfs(k+1,rem-ar[j],sel+[(t,z[i],n,sp[z[i]]) for i,n in al[j].items()])
 dfs(0,D,[]);ni+=1
print('full-star S6 affine layer refinement: original global full histograms',ni,'affine subtypes',len(ccodes),'integer six-layer census strata',nok,'layer demands',D.tolist())
