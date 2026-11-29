from pathlib import Path
p=Path(__file__).resolve().parent;src=(p/'check_full_petal_fold.py').read_text();exec(src[:src.index('stats={}')]);exec(src[src.index('def allowed(c):'):src.index('for t in (2,3,4):')])
def pr(c):
 J=(15,51);o=[i for i in range(64)if i.bit_count()==4 and i not in J];S=[i for i in range(64)if hit(c,i)];w60=sum([0,12,3,2,3,12][i.bit_count()]for i in S if i<32);f=lambda q:sum(1-2*((i&q).bit_count()%2)for i in S);B=8192;return B**2*(60-w60)-60*B*f(63)-60*sum(f(q)for q in o)
assert all(pr(c)>=0 and (pr(c)==0)==(c in lib)for c in unit(6))
for t in (3,4):
 N=2*t+2;gs=[(j,0)for j in range(t)]+[(l,1<<i)for l in range(3)for i in range((t-1).bit_length())];rows=list(unit(N))
 for l,b in gs:
  M=[0,1]
  for j in range(t):
   z=2+2*(j!=l);v=bool(j&b);M.extend((z+v,z+1-v))
  def red(c):
   f=[0]*6
   for i,k in zip(M,c):f[i]+=k
   return tuple(f)
  rows=[r for r in rows if red(r)in lib]
 assert len(rows)==1+9*t and all(allowed(r)for r in rows);print('PASS sparse exposed family',t,'maps',len(gs),'unit candidates',comb(2*N-3,N-1),'genuine retained',len(rows))
