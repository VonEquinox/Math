"""Independent direct-association audit for the pair-capacity change of basis. Does not call any native solver or use its margins."""
from itertools import combinations
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
p=Path(__file__).resolve().parent;n=7;I=range(n);edges=list(combinations(I,2));tri=list(combinations(I,3));types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
def rowtype(r):return types.index(tuple(sorted((1-i for i in r if i!=1),reverse=True)))
def vals(H,t):return sum(sum(r[i]for i in t)==1 for r in H)
def chk(name,rows,k,h):
 H=[[r for r in rows if rowtype(r)==j]for j in range(7)];a,b,c,d,e,y,z=map(len,H);fixed=H[0]+H[2]+H[4]+H[5];E=Counter(tuple(i for i in I if r[i]==0)for r in H[3]);X=Counter(tuple(i for i in I if r[i]==1)for r in H[6]);D=Counter(tuple(i for i in I if r[i]<=0)for r in H[3]);Z=Counter(r.index(-2)for r in H[3]);m=[sum(v for t,v in D.items()if i in t)for i in I];g=[sum(v for s,v in E.items()if i in s)for i in I];dx=[sum(v for s,v in X.items()if i in s)for i in I]
 R={t:vals(rows,t)-k+D[t]for t in tri};B={t:k+R[t]-vals(fixed,t)for t in tri};total=sum(B.values());bs=[sum(B[t]for t in tri if i in t)for i in I]
 V={s:F(20*sum(B[t]for t in tri if set(s)<=set(t))-5*sum(bs[i]for i in s)+2*total,60)for s in edges};Vd=[sum(V[s]for s in edges if i in s)for i in I];A={s:sum(Vd[i]for i in s)-V[s]-2*z for s in edges};inter={s:sum(k for f,k in E.items()if set(f)&set(s))for s in edges};assert all(sum(V[s]for s in combinations(t,2))==B[t]for t in tri);assert all(vals(H[3],t)+D[t]==sum(E[s]for s in combinations(t,2))for t in tri)
 assert all(sum(v for t,v in B.items() if set(t)&set(s))==14*z+2*d+3*A[s] for s in edges);assert all(A[s]==2*X[s]+inter[s] for s in edges);assert sum(A.values())==2*z+11*d and all(dx[i]==sum(A[s]for s in edges if i in s)/2-2*g[i]-d for i in I)
 qr=[s for s in edges if vals(rows,s)==h];assert qr
 q=qr[0];ppm={s:vals(rows,s)-k if s!=q else 0 for s in edges};assert min(ppm.values())>=0
 ze=Counter(r.index(0)for r in H[1]);o=Counter(i for r in H[1]for i in I if r[i]!=1);jd=[dx[i]+vals(fixed,(i,))+b+d-vals(rows,(i,))-g[i]for i in I];assert all(jd[i]==Z[i]+o[i]for i in I)
 K={s:vals(fixed,s)+inter[s]+sum(dx[i]for i in s)-2*X[s]-k for s in edges};Q={s:sum(K[t]for t in edges if set(s)&set(t))for s in edges}
 for s in edges:
  i,j=s;de=sum(v for t,v in D.items()if set(s)<=set(t));av=d-g[i]-g[j]+E[s];lb=E[s]+max(0,Z[i]-av)+max(0,Z[j]-av);ub=E[s]+min(Z[i],g[j]-E[s])+min(Z[j],g[i]-E[s]);assert lb<=de<=ub
  od=sum(set(s)=={u for u in I if r[u]!=1}for r in H[1]);assert od+ppm[s]==K[s]+ze[i]+ze[j]+(k-h)*(s==q)-de
 for i in I:assert Z[i]+sum(ppm[s]for s in edges if i in s)==sum(K[s]for s in edges if i in s)+b+5*ze[i]+(k-h)*(i in q)-2*g[i]-jd[i]
 print('PASS',name,'k,h,d,b',k,h,d,b,'all 35 triple and 21 sharp intersection equations, all owner degree/co-degree bounds')
for f in sorted(p.glob('plant*.native')):
 _,k,h,*_= (p/(f.stem+'.jobs')).read_text().split();chk(f.stem,[tuple(map(int,l.split()))for l in f.read_text().splitlines()],int(k),int(h))
for h in (0,3,5):
 f=p.parent.parent/'height_spectrum'/('h%d.txt'%h)
 if f.exists():chk('punctured13/'+str(h),[tuple(map(int,l.split()))[-7:]for l in f.read_text().splitlines()[1:]if len(l.split())==8 and all(x.lstrip('-').isdigit()for x in l.split())],13,h)
D7=[tuple(-2 if (i-a)%7==0 else 0 if (i-a)%7 in(1,2)else 1 for i in I)for a in I]+[(0,-1,-1,1,1,1,1)]+[tuple(int(i in e)for i in I)for e in edges if e not in ((3,4),(5,6))]
chk('stress:7 actual 311',D7,10,9)
