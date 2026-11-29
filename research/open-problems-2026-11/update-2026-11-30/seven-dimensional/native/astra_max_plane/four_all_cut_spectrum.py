"""Complete actual-cut spectrum of real four-cube covers. Pure integer verification from 55 explicit real equations; finite cone bases; optional explicit integer-real witness at arbitrary parameters. No optimizer and no library beyond the Python standard library."""
from pathlib import Path
from collections import Counter
import json,sys
P=Path(__file__).resolve().parent;X=tuple(range(1,16));BETA=(0,5,4,3,2,3)
def bounds(k,m):
 if k==0:return (0,m)
 if k==1:return (0,m)if m>=4 else (1,0)
 t=12*m-25*k
 if t<0:return (1,0)
 l=max(0,(15*k+BETA[k%6]-6*m)//2)+(2 if t==2 else 1 if t==1 else 0);u=min(m,2*m-(5*k+1)//2)
 if t==1:u-=1+(k==11)
 elif(k,m)in [(7,15),(9,19),(21,44)]:u-=1
 return l,u
def ok(k,m,c):
 if min(k,m,c)<0:return False
 l,u=bounds(k,m);t=12*m-25*k;p=c-3*m+5*k
 return l<=c<=u and not(t==0 and k>=2 and p in (1,2,4,7)or t==1 and k>=2 and p in (3,4))
def prep():
 data=json.loads((P/'certificate_examples/four_all_cut_spectrum.json').read_text());eq={int(key):z for key,z in data['equations'].items()};base={tuple(map(int,key.split(','))):tuple(map(tuple,z))for key,z in data['seeds'].items()}
 for h,(d,*a)in eq.items():assert d>0 and len(a)==4 and h==sum(1<<x for x in X if sum(a[j]for j in range(4)if x>>j&1)==d)
 for (k,m,c),z in base.items():assert all(h in eq and n>0 for h,n in z)and sum(n for h,n in z)==m and sum(n for h,n in z if h.bit_count()==8)==c and min(sum(n for h,n in z if h>>x&1)for x in X)>=k and ok(k,m,c)
 reach={(0,0):1};upper=(5*37+1)//2+2
 for k in range(38):
  for m in range(1,upper+1):
   v=0
   for kr,mr,cr in base:v|=reach.get((k-kr,m-mr),0)<<cr
   reach[k,m]=v
 n=0
 for k in range(1,38):
  for m in range(1,(5*k+1)//2+3):
   expected=sum(1<<c for c in range(m+1)if ok(k,m,c));assert reach[k,m]==expected,(k,m,reach[k,m],expected);n+=bool(expected)
 assert all(reach[12,25]>>c&1 for c in (15,18,20))and reach[12,30]==(1<<31)-1
 return eq,base,reach,n
def build(k,m,c,Q):
 eq,base,reach,n=Q;assert ok(k,m,c);todo=[(k,m,c)];out=Counter()
 while todo:
  k,m,c=todo.pop()
  if not m:assert not k and not c;continue
  if (k,m,c)in base:out.update(dict(base[k,m,c]));continue
  top=4 if k==1 else 1+(5*k+1)//2
  if m>top:
   cc=min(c,top);a=c-cc;b=m-top-a;assert a>=0 and b>=0
   for z,n0 in ((base[0,1,1],a),(base[0,1,0],b)):
    for mask,w in z:out[mask]+=w*n0
   todo.append((k,top,cc));continue
  if k<=37:
   if k==0 and m==1 and c in(0,1):out.update(dict(base[k,m,c]));continue
   term=next(v for v in base if c>=v[2]and (reach.get((k-v[0],m-v[1]),0)>>(c-v[2])&1));todo.extend([term,(k-term[0],m-term[1],c-term[2])]);continue
  s=5*k-2*m;h,C=(25,(15,18,20))if s>=10 else (30,range(31));r=next(j for j in C if ok(k-12,m-h,c-j));todo.extend([(12,h,r),(k-12,m-h,c-r)])
 return {k:v for k,v in out.items()if v}
def validate(k,m,c,z):assert sum(z.values())==m and sum(n for h,n in z.items()if h.bit_count()==8)==c and min(sum(n for h,n in z.items()if h>>i&1)for i in X)>=k
def main():
 Q=prep();eq,base,reach,n=Q;print('PASS',len(eq),'genuine real equations,',len(base),'primitive triples, complete native generating closure for',n,'feasible base pairs through k=37');assert sum(1 for _ in eq)==55 and len(base)==71
 if len(sys.argv)==4:
  k,m,c=map(int,sys.argv[1:]);
  if not ok(k,m,c):print('NO: analytic spectrum excludes',k,m,c);return
  z=build(k,m,c,Q);validate(k,m,c,z);print('YES; [rhs,a1,a2,a3,a4] and multiplicities:');print(json.dumps([[eq[h],v]for h,v in sorted(z.items())]));return
 for k in (1,2,7,25,37,38,39,41,47,60,91,136,253):
  for m in range(max(1,(25*k+11)//12),(5*k+1)//2+5):
   ll,hh=bounds(k,m)
   for c in {ll,ll+1,hh,(ll+hh)//2,hh-1}:
    if ok(k,m,c):validate(k,m,c,build(k,m,c,Q))
 print('PASS constructive recurrence at low, transition and higher parameters; e.g. k=12,m=25 -> cuts',[z for z in range(26)if ok(12,25,z)])
if __name__=='__main__':main()
