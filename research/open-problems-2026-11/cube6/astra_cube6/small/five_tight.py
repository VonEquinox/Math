"""Exact Walsh inversion for five-dimensional harmonic small-slack covers,
with no numerical optimization. Handles all maximal traces of weight 1.
Presented arguments require budget strictly below the second-type deficit."""
from five14_explore import *
from itertools import combinations_with_replacement as cwr
from collections import defaultdict,Counter
import math,json
from pathlib import Path
P=Path(__file__).parent
edge=list(combinations(range(6),2));ie={v:j for j,v in enumerate(edge)}
def eid(i,j):return ie[tuple(sorted((i,j)))]
tcol=[[j for j,c in enumerate(b) if tuple(sorted(c,reverse=True))==t] for t in types]
ct={}
for j,c in enumerate(b):
 aa=[i for i,x in enumerate(c) if x>0];tt=tuple(sorted(c,reverse=True))
 if tt==types[0]:ct[('A',aa[0])]=j
 if tt==types[1]:ct[('B',c.index(3),c.index(1))]=j
 if tt==types[2]:ct[('C',*aa)]=j
 if tt==types[3]:ct[('D',c.index(2),*[i for i in aa if c[i]==1])]=j
 if tt==types[4]:ct[('E',*[i for i in range(6) if not c[i]])]=j
Q4=np.array([chars[4].index(63^(1<<i|1<<j)) for i,j in edge])
Q2=np.array([chars[2].index(1<<i|1<<j) for i,j in edge])
W4=W(chars[4])[Q4];W2=W(chars[2])[Q2];F4=F[4][Q4];F2=F[2][Q2]
S6=list(permutations(range(6)))
gm=[]
for g in S6:
 row=[0]
 for v in range(1,32):
  z=sum(1<<g[i] for i in range(6) if v>>i&1);row.append(z^63 if z&32 else z)
 gm.append(row)
def eps(B):
 # sorted multiset of vertices, then exact S6 orbit under all point relabelings.
 V=[(x,(12,3,2)[min(x.bit_count(),6-x.bit_count())-1]) for x in range(1,32)]
 seen=set();by=[]
 def rec(j,b,s):
  if b==0:
   c=tuple(s)
   if c in seen:return
   seen.update(tuple(sorted(g[q] for q in c)) for g in gm);by.append(c);return
  for a in range(j,len(V)):
   x,w=V[a]
   if w<=b:rec(a,b-w,s+[x])
 rec(0,B,[]);return by
def cohorts(e,K,M,stats):
 tt=np.full(32,K,dtype=int);tt[0]=0
 for x in e:tt[x]+=1
 top=int(-(W(chars[6])@tt)[0]);T4=W4@tt;T2=W2@tt
 if top<0 or top%5:return
 top//=5
 for nc in range(top//2+1):
  for A in cwr(tcol[0],top-2*nc):
   for C in cwr(tcol[2],nc):
    hi=A+C;Wvec=F4[:,hi].sum(1)-T4
    if min(Wvec)<0 or any(Wvec%4):continue
    Wvec=Wvec//4; stats['hi']+=1
    R0=F2[:,hi].sum(1)-T2
    def sdeg(z,ss):
     if z==6:yield ss;return
     ub=min(Wvec[t] for t,e in enumerate(edge) if z in e)
     for t in range(ub+1):
      if all(s+t<=Wvec[eid(i,z)] for i,s in enumerate(ss)):yield from sdeg(z+1,ss+[t])
    for ss in sdeg(0,[]):
     totB=sum(ss);Wm=[int(w)-ss[i]-ss[j] for w,(i,j) in zip(Wvec,edge)]
     zopts=[[(v,(s-v)//3) for v in range(s%3,s+1,3)] for s in Wm]
     baset=sum(x[0][0] for x in zopts)
     if totB<baset or (totB-baset)%3:continue
     for td in product(*zopts):
      t,Z=zip(*td)
      if sum(t)!=totB or sum(Z)+totB+len(hi)>M:continue
      stats['quart']+=1;ar=[q for q,v in enumerate(t) for _ in range(v)]
      DD=[q for q,v in enumerate(Z) for _ in range(v)];nr=M-len(hi)-sum(Z)-totB
      if int(F[0][0,hi].sum())+8*totB+12*sum(Z)+16*nr!=int(tt.sum()):continue
      def orient(h,rr,selected):
       if h==len(ar):
        if not any(rr): yield selected
        return
       i,j=edge[ar[h]]
       # s_j = #type B with 1 at j. Next B has 3 at the opposite endpoint.
       if rr[i]:
        rr[i]-=1;yield from orient(h+1,rr,selected+[ct['B',j,i]]);rr[i]+=1
       if rr[j]:
        rr[j]-=1;yield from orient(h+1,rr,selected+[ct['B',i,j]]);rr[j]+=1
      # All B orientation duplicates harmless; eventually enumerate exact test vectors only.
      for BC in {tuple(sorted(v)) for v in orient(0,list(ss),[])}:
       r=R0+F2[:,BC].sum(1)
       if any(r%4):continue
       r=r//4
       dirs = [[ct['D',k,*edge[q]] for k in range(6) if k not in edge[q]] for q in DD]
       # Meet-in-the-middle over the normal that carries coefficient 2 on each type-D locus.
       cut=len(dirs)//2;left=defaultdict(list)
       def key(v):return bytes(((v%4).astype(np.uint8)))
       for x in product(*dirs[:cut]):
        y=F2[:,x].sum(1)//4
        left[key(y)].append(x)
       for x in product(*dirs[cut:]):
        y=F2[:,x].sum(1)//4+r
        for zz in left.get(key(-y),()):
         q=y+F2[:,zz].sum(1)//4
         assert not any(q%4)
         if min(q)<0 or sum(q)//4!=nr:continue
         E=[ct[('E',*ee)] for ee,n in zip(edge,q//4) for j in range(n)]
         allc=list(hi)+list(BC)+list(x)+list(zz)+E
         assert len(allc)==M and (a[:,allc].sum(1)==tt).all()
         stats['exact']+=1;yield allc
def main(K,M):
 B=60*M-137*K;assert 0<=B<12
 e=eps(B);stats=Counter();print('budget',B,'excess S6-orbits',len(e),flush=True)
 for n,ee in enumerate(e):
  for cover in cohorts(ee,K,M,stats):
   out=[[1,[1-q for q in b[i][:5]],z] for i,z in sorted(Counter(cover).items())]
   (P/f'n5-{K}-{M}.json').write_text(json.dumps(out));print('exact witness',K,M,'stats',stats);return
 print('no covers',K,M,dict(stats))
if __name__=='__main__':main(*map(int,sys.argv[1:]))
