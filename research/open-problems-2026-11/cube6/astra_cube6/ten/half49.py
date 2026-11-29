"""All cyclically invariant tight 49-plane twenty-covers in six dimensions, and exact
subset testing. The extracted 25 planes are NOT assumed invariant. Uses Python+NumPy only.
The prerequisites for a 25-cover are independent earlier results: 10..12 distinct true cuts.
All hash comparisons are only one-sided filtering; every collision is verified on 63 rows.
"""
import numpy as np,itertools as it,collections,sys,json,time
from pathlib import Path
V=[v for v in range(1,128)if v.bit_count()<=3];A=sorted(set(tuple(collections.Counter(z)[i]for i in range(7))for z in it.combinations_with_replacement(range(7),5)));ia={a:j for j,a in enumerate(A)}
H=np.array([[sum((1-a[i])for i in range(7)if v>>i&1)==1 for v in V]for a in A],np.int16)
is_c=np.array([a.count(1)==5 for a in A],np.int16)
rot=lambda a:a[-1:]+a[:-1];oc=[];seen=set()
for j,a in enumerate(A):
 if a in seen:continue
 ss=[]
 for _ in range(7):ss.append(ia[a]);seen.add(a);a=rot(a)
 oc.append(ss)
rotb=lambda x:((x<<1)&127)|(x>>6);ix=[];vz=set()
for j,v in enumerate(V):
 if v in vz:continue
 ix.append(j)
 for i in range(7):vz.add(v);v=rotb(v)
assert len(ix)==9 and len(oc)==66
M=np.array([H[g].sum(0)[ix]for g in oc],np.int16)
from collections import defaultdict
left=defaultdict(list)
for abc in it.combinations_with_replacement(range(66),3):
 val=tuple((M[abc[0]]+M[abc[1]]+M[abc[2]]).tolist());left[val].append(abc)
solutions=[]
for abcd in it.combinations_with_replacement(range(66),4):
 a,b,c,d=abcd;t=tuple((20-M[a]-M[b]-M[c]-M[d]).tolist())
 for l in left.get(t,[]):
  if l[-1]<=a:solutions.append(l+abcd)
print("all C7 exact 49/20 systems",len(solutions),"unique",len(set(solutions)),flush=True)
counts=collections.Counter();targets=[]
for args in solutions:
 rr=collections.Counter(j for s in args for j in oc[s]);cunique=sum(is_c[j]for j in rr);counts[cunique]+=1
 if cunique>=10:targets.append(args)
print("distinct true cuts",counts,flush=True)
t_of={j:t for t,rows in enumerate(oc)for j in rows};ims=[]
for w in range(1,7):
 perm=[(w*i)%7 for i in range(7)];tmap=[]
 for z in oc:
  a=A[z[0]];q=[0]*7
  for i,g in enumerate(a):q[perm[i]]=g
  tmap.append(t_of[ia[tuple(q)]])
 ims.append(tmap)
def canon(a):return min(tuple(sorted(k[j]for j in a))for k in ims)
def bins(args):
 rr=collections.Counter(args);os=list(rr);out=[]
 ivU=[7 if is_c[oc[t][0]]else 7*rr[t]for t in os]
 X=[M[z]for z in os];qs=[]
 def dfs(j,n,pc,cover):
  if n>25 or n+sum(ivU[j:])<25 or pc>12:return
  if j==len(os):
   if pc>=10 and min(cover)>=70:out.append(tuple(qs))
   return
  g=os[j];lo=max(0,25-n-sum(ivU[j+1:]));hi=min(ivU[j],25-n)
  for q in range(lo,hi+1):
   qs.append(q);dfs(j+1,n+q,pc+int(is_c[oc[g][0]])*q,cover+q*X[j]);qs.pop()
 dfs(0,0,0,np.zeros(9,np.int16));return rr,os,out
import math
P7=[];vmap={v:j for j,v in enumerate(V)}
for j in ix:
 o=[];v=V[j]
 for k in range(7):o.append(vmap[v]);v=rotb(v)
 P7.append(np.array(o,dtype=int))
def mixture(orb,q,cap,anchor):
 rr=np.array([v for v in it.product(range(cap+1),repeat=7)if sum(v)==q and (not anchor or all(v<=v[k:]+v[:k]for k in range(1,7)))],dtype=np.int16)
 assert len(rr)
 return rr,rr@H[oc[orb]]
rng=np.random.default_rng(1234);keys=rng.integers(0,2**64,size=63,dtype=np.uint64)
def hsum(ch):
 return ch.astype(np.uint64)@keys
def probe(a,fr,z,cnt,demand=None):
 proof=demand is None
 need=np.full(63,10,dtype=int)if proof else np.array(demand,dtype=int)
 qr=list(z);rep=[min(1,fr[g])if is_c[oc[g][0]]else fr[g]for g in a]
 raw=[mixture(g,n,b,False)for g,n,b in zip(a,qr,rep)]
 anchor=max(range(len(a)),key=lambda i:len(raw[i][0]));raw[anchor]=mixture(a[anchor],qr[anchor],rep[anchor],proof)
 sizes=[len(r[0])for r in raw];nf=len(a);bits=min(range(1<<nf),key=lambda ds:max(math.prod(sizes[j]for j in range(nf)if ds>>j&1),math.prod(sizes[j]for j in range(nf)if not(ds>>j&1))))
 left=[i for i in range(nf)if bits>>i&1];right=[i for i in range(nf)if not(bits>>i&1)]
 sl=(np.array(qr)@M[a])-np.array([need[i].sum()for i in P7]);assert min(sl)>=0
 w=np.zeros(63,np.uint64);tight=np.flatnonzero(sl==0).tolist();ex=[np.uint64(0)]
 if tight:
  for j in tight:w[P7[j]]=keys[P7[j]]
 else:
  j=int(np.argmin(sl));t=int(sl[j]);w[P7[j]]=keys[P7[j]]
  ex=[np.asarray(keys[list(tup)],dtype=np.uint64).sum(dtype=np.uint64)for tup in it.combinations_with_replacement(P7[j],t)]
 hashes=[val.astype(np.uint64)@w for rr,val in raw]
 def half(ids):
  v=np.zeros(1,np.uint64)
  for j in ids:v=(v[:,None]+hashes[j][None,:]).ravel()
  return v
 lhv=half(left);order=np.argsort(lhv);srt=lhv[order];rhv=half(right);cnt["half"]+=len(lhv)+len(rhv)
 def full(lc,rc):
  vals=np.zeros((len(lc),63),np.int16);qids={}
  for ids,choices in [(left,lc),(right,rc)]:
   for j in reversed(ids):
    qid=choices%sizes[j];choices=choices//sizes[j];vals+=raw[j][1][qid];qids[j]=qid
  pos=np.flatnonzero((vals>=need).all(1))
  if pos.size:
   ix0=pos[0];out={}
   for j in range(nf):
    for col,v0 in zip(oc[a[j]],raw[j][0][qids[j][ix0]]):
     if v0:out[col]=int(v0)
   assert sum(out.values())==25 and min(sum(H[j]*q for j,q in out.items())-need)>=0
   return out
 def check(R,lo,hi):
  if not len(R):return
  lens=hi-lo;ks=np.cumsum(lens);N=int(ks[-1])
  if N>50000 and len(R)>1:
   t=len(R)//2;return check(R[:t],lo[:t],hi[:t])or check(R[t:],lo[t:],hi[t:])
  cnt["matched"]+=N
  rr=np.repeat(R,lens);ll=order[np.arange(N)+np.repeat(lo-(ks-lens),lens)]
  return full(ll,rr)
 target=np.uint64(sum(int(t)*int(q)for t,q in zip(w,need))%2**64)
 for t in ex:
  with np.errstate(over="ignore"):key=target+t-rhv
  lo=np.searchsorted(srt,key,side="left");hi=np.searchsorted(srt,key,side="right");rr=np.flatnonzero(hi>lo)
  if (ans:=check(rr,lo[rr],hi[rr])):return ans
 return None
for j,orbi in enumerate(oc):
 for k,pts in enumerate(P7):assert np.all(H[orbi][:,pts].sum(1)==M[j,k])
classes=collections.Counter(canon(a)for a in targets);assert len(classes)==7 and sorted(classes.values())==[3,6,6,6,6,6,6]
total=collections.Counter();sem=0;controlled=False
for fid,ar in enumerate(sorted(classes)):
 if len(sys.argv)>1 and fid not in map(int,sys.argv[1:]):continue
 fr,os,ps=bins(ar);assert np.all(20==sum(H[j]*q for k,q in fr.items()for j in oc[k]))
 snap=collections.Counter()
 if not controlled and ps:
  qq=ps[0]
  need=sum((mixture(g,n,min(1,fr[g])if is_c[oc[g][0]]else fr[g],False)[1][0]for g,n in zip(os,qq)),start=np.zeros(63,dtype=np.int16))
  assert probe(os,fr,qq,collections.Counter(),need)
  controlled=True;print("PASS synthetic positive 25-column control on all 63 coordinates",flush=True)
 for profile in ps:
  ans=probe(os,fr,profile,snap);sem+=1
  if ans:print("GENUINE25",fid,ans,flush=True);raise SystemExit
 total.update(snap);print("exact symmetric carrier",fid,"rotational systems",classes[ar],"profiles",len(ps),"stats",dict(snap),flush=True)
print("PASS selected 49/20 carriers have no 25-column ten-fold submultiset",sem,dict(total),flush=True)

