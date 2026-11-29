from pathlib import Path
from itertools import combinations
from collections import Counter
p=Path(__file__).resolve().parent;I=range(7);EE=list(combinations(I,2));TT=list(combinations(I,3));U=((5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,1,1,1,1));rowid=lambda r:U.index(tuple(sorted([1-v for v in r if v!=1],reverse=True)));hit=lambda r,t:sum(r[i]for i in t)==1
def rowcheck(r):
 j=rowid(r);a=list(r)
 for i,x in enumerate(r):
  v=sum(hit(r,e)for e in EE if i in e)-sum(hit(r,t)for t in TT if i in t)-hit(r,(i,))
  expect=[-1+int(x==-4),5*int(x==0),-5+5*(int(x==-2)-int(x==-1)),0,-6+10*int(x==0),-3,-6][j]
  assert v==expect,(r,i,v,expect)
def gen(a,n):
 if len(a)==6:yield a+(1-n,);return
 for j in range(n+1):yield from gen(a+(1-j,),n-j)
rows=list(gen((),5)); assert len(rows)==462
for r in rows:rowcheck(r)
print('PASS all 462 true normalized hyperplanes, 3234 independently counted native local identities')
for f in sorted(p.glob('plant*.native')):
 H=[tuple(map(int,q.split()))for q in f.read_text().splitlines()]; k,h=map(int,(p/(f.stem+'.jobs')).read_text().split()[1:3]);val=lambda t:sum(hit(r,t)for r in H);ct=Counter(rowid(r)for r in H);q=next((e for e in EE if val(e)==h),None)
 if q is None or any(val((i,))!=k for i in I)or any(val(e)<k for e in EE if e!=q):continue
 pd={e:0 if e==q else val(e)-k for e in EE};tt={t:val(t)-k for t in TT}
 for i in I:
  a=sum(rowid(r)==0 and r[i]==-4 for r in H);n=sum(rowid(r)==1 and r[i]==0 for r in H);ca=sum(rowid(r)==2 and r[i]==-2 for r in H);cb=sum(rowid(r)==2 and r[i]==-1 for r in H);ee=sum(rowid(r)==4 and r[i]==0 for r in H);C=10*k-ct[0]-5*ct[2]-6*ct[4]-3*ct[5]-6*ct[6];D=sum(v for e,v in pd.items()if i in e);t=sum(v for T,v in tt.items()if i in T); assert D==t+(k-h)*(i in q)+a+C+5*(n+ca-cb+2*ee)
 print('PASS actual deck',f.stem,'k',k,'h',h,'P',sum(pd.values()),'T',sum(tt.values()))
