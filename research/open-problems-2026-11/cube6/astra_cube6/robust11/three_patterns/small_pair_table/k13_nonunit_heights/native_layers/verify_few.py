"""Independent small native decoder. Orbit-cover by removing all 5040 images of each full actual other-row multiset; no canonical-prefix assumption. Check real oriented 41 arcs by bounded graph for their endpoint matrix (NOT a surplus-graph enumeration)."""
from itertools import permutations,combinations_with_replacement as cw,combinations,product
from collections import Counter
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;C=sorted((tuple(1-u.count(i)for i in range(7))for u in cw(range(7),5)),reverse=True);idx={c:i for i,c in enumerate(C)}
num=lambda c:tuple(sorted((1-v for v in c if v!=1),reverse=True));family=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,1,1,1,1)];pool=[[i for i,c in enumerate(C)if num(c)==s]for s in family];E=list(combinations(range(7),2));T3=list(combinations(range(7),3));hit=lambda c,v:sum(c[i]for i in v)==1
P2=[[int(hit(c,v))for v in E]for c in C];P3=[[int(hit(c,v))for v in T3]for c in C];D12=[[j for j,uv in enumerate(E)if i in uv]for i in range(7)];D13=[[j for j,v in enumerate(T3)if i in v]for i in range(7)];D23=[[j for j,v in enumerate(T3)if set(e)<=set(v)]for e in E];triE=[[E.index(e)for e in combinations(t,2)]for t in T3];masks=[sum(1<<i for i in e)for e in E];G=list(permutations(range(7)));P=[[idx[tuple(c[i]for i in g)]for c in C]for g in G]
def degboxes(L,U,goal,i=0):
 if i==len(L):
  if not goal:yield ()
  return
 remL=sum(L[i+1:]);remU=sum(U[i+1:])
 for x in range(max(L[i],goal-remU),min(U[i],goal-remL)+1):
  for v in degboxes(L,U,goal-x,i+1):yield (x,)+v
def graphs(deg,cap):
 # Eliminate the first positive stub vertex, not the C++ min-degree heuristic.
 s=list(deg);m=[0]*21
 def go():
  if not any(s):yield tuple(m);return
  i=next(j for j,v in enumerate(s)if v);n=s[i];s[i]=0;O=[(e,j if r==i else r)for e,(r,j)in enumerate(E)if(r==i or j==i)and s[j if r==i else r] and cap[e]]
  for row in degboxes([0]*len(O),[min(s[j],cap[e])for e,j in O],n):
   for (e,j),u in zip(O,row):s[j]-=u;m[e]=u
   yield from go()
   for (e,j),u in zip(O,row):s[j]+=u;m[e]=0
  s[i]=n
 yield from go()
def verify(rr,cs,k,h):
 N1=[sum(C[j][i]==1 for j in rr)for i in range(7)];N2=[sum(P2[j][i]for j in rr)for i in range(21)];N3=[sum(P3[j][i]for j in rr)for i in range(35)];n1=[sum(N3[t]for t in v)for v in D13];n2=[sum(N3[t]for t in v)for v in D23];b,z=cs[1],cs[6];ts=sum(N3)+20*z-35*k
 l=[max(0,k-N1[i]-b,(15*k-8*z-n1[i]+1)//2)for i in range(7)];u=[min(z,k-N1[i])for i in range(7)];cnt=[1,0,0,0,0]
 for r0 in product(range(3),repeat=6):
  r=r0+((2*z-sum(r0))%3,);L=[l[i]+(r[i]-l[i])%3 for i in range(7)];U=[u[i]-(u[i]-r[i])%3 for i in range(7)]
  if any(x>y for x,y in zip(L,U))or not sum(L)<=2*z<=sum(U):continue
  if sum((2*(r[i]+r[j])+2*z+n2[e]-5*k)%6 for e,(i,j)in enumerate(E))>3*ts:continue
  for a in degboxes([0]*7,[(v-w)//3 for v,w in zip(U,L)],(2*z-sum(L))//3):
   d=[x+3*y for x,y in zip(L,a)];upper=[(2*(d[i]+d[j])+2*z+n2[e]-5*k)//6 for e,(i,j)in enumerate(E)]
   need=[sum(upper[e]for e in v)-d[i]for i,v in enumerate(D12)];cnt[1]+=1
   if min(need)<0 or min(upper)<0:continue
   for delta in graphs(need,upper):
    cut=[x-y for x,y in zip(upper,delta)];cnt[2]+=1
    if any(N3[t]+sum(d[i]for i in tri)-2*sum(cut[e]for e in triE[t])<k for t,tri in enumerate(T3)):continue
    cnt[3]+=1;rdeg=[d[i]-k+N1[i]+b for i in range(7)];assert min(rdeg)>=0 and max(rdeg)<=b and sum(rdeg)==2*b
    for yy in degboxes([0]*7,rdeg,b):
     cv=[d[i]+d[j]-2*cut[e]+N2[e]+yy[i]+yy[j]-k for e,(i,j)in enumerate(E)]
     for q,(i,j)in enumerate(E):
      if cv[q]+k-h>min(rdeg[i],rdeg[j]):continue
      cc=cv.copy();cc[q]+=k-h
      if min(cc)<0:continue
      rd=rdeg.copy();rd[i]-=cc[q];rd[j]-=cc[q];take=cc[q];cc[q]=0
      for A in graphs(rd,cc):
       A=list(A);A[q]=take;cnt[4]+=1
       # Check a directed orientation directly by enumerating all b directed unit rows, no subset inequality or max-flow.
       edges=[E[e]for e,v in enumerate(A)for _ in range(v)]
       for dirs in product((0,1),repeat=b):
        hist=[0]*7
        for (i,j),s in zip(edges,dirs):hist[(i,j)[s]]+=1
        assert tuple(hist)!=yy,('positive real system',rr,cut,edges,dirs)
 return cnt
for line in (p/'four_hard.jobs').read_text().splitlines():
 n,k,h,*c=line.split();cs=list(map(int,c));parts=[tuple(cw(pool[i],v))for i,v in enumerate(cs)if i not in (1,6)and v];ums=set();count=[0]*5
 for qq in product(*parts):
  qr=tuple(sorted(j for q in qq for j in q))
  if qr in ums:continue
  ums.update(tuple(sorted(g[j]for j in qr))for g in P)
  ct=verify(qr,cs,int(k),int(h));count=[a+b for a,b in zip(count,ct)]
 from math import prod
 assert len(ums)==prod(map(len,parts))
 print('PASS',n,'all labelled other multisets',len(ums),'actual full S7 orbits / degree residues / cut graphs / triples / final unoriented',count,flush=True)
