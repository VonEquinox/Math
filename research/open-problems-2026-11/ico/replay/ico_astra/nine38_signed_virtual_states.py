"""Physical-source, status-level signed virtual pencil contractions for the original N38 charts. Bracket products certify each plane normal's equality or inequality at x=l_i ∩ l_j; unknown remains genuinely optional. A nonzero support of a scalar native K6 flow cannot have a single row; two force physical antipodes; three known nonzero form a K6 triangle. Extra virtual two-lines include intersections that are not among the original listed source axes. This gives a static status exclusion before any numerical/physical point assignments."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import json
T=Path(__file__).resolve().parent/'nine_true_top'
def brtests(C,side,grp,rank):
 hh=sum(c.bit_count()==3 for c in C);H=[];sg=[];car=[]
 for j,c in enumerate(C[:hh]):
  ss={grp[i]for i in range(11)if c>>i&1};b=sum(1<<i for i in ss);assert rank[b]==2;pa={i for i,g in enumerate(grp)if rank[b|1<<g]==2};car.append(pa);sg.append([0 if i in pa else 1 if side[j]>>i&1 else -1 for i in range(11)])
 distinct=sorted({tuple(sorted(u))for u in car});Ix={tuple(sorted(u)):i for i,u in enumerate(car)};pairs={tuple(sorted(u)):[(a,b)for a,b in combinations(sorted(u),2)if grp[a]!=grp[b]]for u in car};D={}
 for u,v in combinations(distinct,2):
  i,j=Ix[u],Ix[v];known0=0;known1=0
  for k,look in enumerate(car):
   eq=ne=False
   for a,b in pairs[tuple(sorted(look))]:
    p,q=sg[i][a]*sg[j][b],sg[i][b]*sg[j][a];eq|=not(p or q);ne|=bool((p or q)and p*q<=0)
   if eq and ne:return None
   if eq:known0|=1<<k
   if ne:known1|=1<<k
  D[(known0,known1)]=True
 for a in range(11):
  z=sum(1<<j for j,u in enumerate(car)if a in u);D[z,((1<<hh)-1)^z]=True
 return list(D)
def possible(F,D):
 if D is None:return False
 pairs=set();anti3=[];four=[]
 for z,ne in D:
  M=F&~z;f=ne&F;n=M.bit_count()
  if n==1 and f:return False
  if n==2 and f:pairs.add(M)
  if n==3 and M==f:anti3.append(M)
  if n==4 and M==f:four.append(M)
 p=0
 for w in pairs:
  if p&w:return False
  p|=w
 if any(u&w==u for u in pairs for w in anti3):return False
 # Exact 3-row native supports each form an honest triangle on distinct stress edges of K6. Two different such triangles sharing two known physical edges must have the SAME third unoriented edge; their third physical targets must therefore be an antipodal pair. Transport any forced reverse labels before comparing more triangles. This is specific to the proven simple-graph model, not true of arbitrary rank-five matroids with four-point projective lines.
 q=list(pairs)
 while 1:
  mp={i:min(j for j in range(16)if w>>j&1)for w in q for i in range(16)if w>>i&1}
  def ab(m):return sum(1<<j for j in {mp.get(i,i)for i in range(16)if m>>i&1})
  G=[(ab(m),m)for m in set(anti3)];assert all(t for t,_ in G)
  if any(u.bit_count()<3 for u,v in G):return False
  done=True
  for i,(u,s)in enumerate(G):
   for v,t in G[:i]:
    if (u&v).bit_count()!=2:continue
    a=next(j for j in range(16)if s>>j&1 and not((u&v)>>mp.get(j,j)&1));b=next(j for j in range(16)if t>>j&1 and not((u&v)>>mp.get(j,j)&1))
    z=(1<<a)|(1<<b)
    if a==b:continue
    if any(w&z and w!=z for w in q):return False
    if z not in q:q.append(z);done=False
  if done:break
 return True
def main():
 old=json.load((T/'exactstatus38.json').open());sf=T/'exactstatus38_static.json';old.update(json.load(sf.open())if sf.exists()else{});D=set(json.load((T/'pending38_final.json').open()));X=json.load((T/'run38.json').open());out={};ct=Counter()
 for i,m,n,ng,*v in X:
  if i not in D or i in out:continue
  C=list(map(int,v[0].split()[2:2+n]));r=list(map(int,v[-2].split()));sg=list(map(int,v[-1].split()));tests=brtests(C,sg,r[:11],r[11:]);o=old[str(i)];Q=[f for f in o if possible(f,tests)];out[i]=Q;ct[len(o),len(Q)]+=1
 q=T/'exactstatus38_virtual.json';q.write_text(json.dumps(out,separators=(',',':')));print('PASS signed given true status, bracket-certified full virtual intersections + K6 triangle-pair opposite propagation',len(out),'sources',sum(len(old[str(i)])for i in out),'->',sum(map(len,out.values())),'all statuses ruled out',sum(not l for l in out.values()),'hist',dict(sorted(ct.items())),flush=True)
if __name__=='__main__':main()
