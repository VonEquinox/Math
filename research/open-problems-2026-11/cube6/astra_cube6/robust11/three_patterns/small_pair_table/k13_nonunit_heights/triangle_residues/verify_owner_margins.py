from pathlib import Path
from itertools import combinations
from collections import Counter
p=Path(__file__).resolve().parent;E=list(combinations(range(7),2));T=list(combinations(range(7),3));nt=hall=sat=0
for fn in sorted(p.glob('plant*.native')):
 name=fn.stem;s=(p/f'{name}.jobs').read_text().split();_,k,h,*kinds=s;k,h=int(k),int(h);a,b,c,d,e,y,z=map(int,kinds);A=[tuple(map(int,l.split()))for l in fn.read_text().splitlines()];types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];H=[[]for t in types]
 for r in A:H[types.index(tuple(sorted([1-i for i in r if i!=1],reverse=True)))].append(r)
 aT=lambda r:tuple(i for i,x in enumerate(r)if x<=0);dc=Counter(aT(r)for r in H[3]);ec=Counter(aT(r)for r in H[4]);yc=Counter(tuple(i for i,x in enumerate(r)if x==0)for r in H[5]);w=Counter({u:sum(sum(r[i]for i in u)==1 for r in A)-k+dc[u]+ec[u]for u in T})
 uq=Counter((r.index(-2))for r in H[3]);vq=Counter((r.index(0))for r in H[4]);oq=Counter(i for r in H[1]for i,x in enumerate(r)if x!=1);s0=13*k-8*z-3*y+2*b+d-4*e
 for i in range(7):
  deg=lambda X:sum(v for t,v in X.items()if i in t);xs=sum(2*(r[i]==1)-sum(sum(r[j]for j in t)==1 for t in T if i in t)for r in H[0]+H[2])
  assert 3*deg(yc)+2*oq[i]==s0+deg(w)-6*deg(dc)-3*deg(ec)+4*uq[i]+6*vq[i]+xs
  assert uq[i]%3==(2*oq[i]-s0-deg(w)-xs)%3;assert 6*(deg(dc)-vq[i])==s0+deg(w)+xs-3*deg(ec)-3*deg(yc)+4*uq[i]-2*oq[i];nt+=1
 counts=[sum(r[i]+r[j]==1 for r in A)for i,j in E];q=counts.index(h);pe=[v-k if j!=q else (h-k)%3 for j,v in enumerate(counts)];events=[]
 for r in H[3]+H[4]:
  u=aT(r);owner=r.index(-2)if r in H[3]else 7
  ed=[E.index(t)for t in combinations(u,2)if(owner in t if owner!=7 else all(r[i]==-1 for i in t))];assert len(ed)==(2 if owner!=7 else 1);events.append((u,owner,ed))
 for m in range(len(events)+1):
  if m:w[events[m-1][0]]-=1
  L=pe[:];need=Counter()
  for t,o,es in events[m:]:
   need[o]+=1
   for j in es:L[j]+=1
  R=[l%3 for l in L];jumps=sum(L)//3-sum(R)//3;B={j for j,v in enumerate(R)if v};active=set(j for j,v in enumerate(L)if v);assert len(active-B)<=jumps;good={}
  for v in need:
   good[v]={t for t in T if w[t]and (any(E.index(e)in active for e in combinations(t,2))if v==7 else v in t and all(E.index(tuple(sorted([v,i])))in active for i in t if v!=i))}
  for n in range(len(need)+1):
   for X in combinations(need,n):
    assert sum(need[i]for i in X)<=sum(w[t]for t in set().union(*(good[i]for i in X)));hall+=1;sat+=jumps==0
 print('PASS true marginal + physical Hall inequalities',name,k,h,'mixed high',a,c,'actual41,311,221',b,d,e)
print('degree identities',nt,'all subset capacities',hall,'including no extra +3 on edge layer',sat)
