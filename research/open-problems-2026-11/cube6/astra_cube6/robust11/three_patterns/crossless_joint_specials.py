"""For h=2..5 through noncut 2111s, classify the admissible exceptions among remaining avoiding-q sheets. Use exact stabilizer on marked exceptional sheets and equality of signatures for the 6 orientations of each B-edge."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'pair_mitm_prepare.py').read_text().split("target=[];Qlab=[]")[0])
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
BB=list(combinations(range(2,7),2));ssig=[];F=[];z2h=[(0,0,0,0,0)]
for (b,c)in BB:
 T=set(range(2,7))-{b,c};group=[]
 for i in(0,1):
  for k in sorted(T):
   a=[1 if j==i or j in T and j!=k else -1 if j==k else 0 for j in range(7)];m=(x@a[:6]==1).astype(int);assert m[3] and m[0]==0 and int(u@m)==60 and int(v@m)==57;group.append((signature(m[V]),m[V]))
 assert len(set(s for s,m in group))==1;ssig.append(group[0][0]);F.append(group[0][1])
assert len(set(ssig))==10
eact=[tuple(BB.index(tuple(sorted((g.index(i),g.index(j)))))for i,j in BB)for g in G]
glob=defaultdict(list);glob['bil']=[(i,)for i,(l,m)in enumerate(loss)if l and m and all(M[i]>=i for M in pm)];glob['uni']=[(i,)for i,(l,m)in enumerate(loss)if(l==0)!=(m==0)and all(M[i]>=i for M in pm)]
for i,(l,m)in enumerate(loss):
 if not l or m or not all(P[i]>=i for P in pm):continue
 for j,(a,b)in enumerate(loss):
  if not b or a or not all(P[j]>=j for P in pm if P[i]==i):continue
  glob['biuni'].append((i,j))
sg=[(w(s),w(s^3))for s in V];kw=set(sg)
@lru_cache(None)
def ch(a,b):
 return a==b==0 or (a>=0 and b>=0 and any(ch(a-i,b-j) for i,j in kw))
for h in range(2,6):
 aa,bb=25-2*h,25-3*h;tar=[];stat=Counter()
 for typ,pp in glob.items():
  for L in pp:
   a=aa-sum(loss[i][0] for i in L);b=bb-sum(loss[i][1] for i in L)
   if not ch(a,b):continue
   st=[j for j,P in enumerate(pm) if all(P[i]==i for i in L)];ks=set(eact[j] for j in st);assert len(ks)>=1
   rem=D[:,list(L)].sum(axis=1)-11*np.ones(62,dtype=int)
   for e in combinations_with_replacement(range(10),h):
    if any(tuple(sorted(g[i] for i in e))<e for g in ks):continue
    tar.append((typ,L,e,int(a),int(b),signature(rem+sum(F[j]for j in e))));stat[typ,a,b]+=1
 out=p/f'crossless-h{h}-special-mitm.in';dt=[]
 with out.open('w')as f:
  print(len(A),len(B),len(tar),file=f)
  for i in A+B:print(V[i],w(V[i]),w(V[i]^3),*signature(eye[i]),file=f)
  for i,(typ,L,e,a,b,s)in enumerate(tar):
   print(i,a,b,*s,file=f);dt.append((i,typ,L,e,a,b))
 (p/f'crossless-h{h}-special-targets.txt').write_text('\n'.join(map(str,dt))+'\n')
 print('h',h,'exceptional orbit sums',len(tar),'breakdown',dict(stat),flush=True)
