"""Independently propagate real native target marks in true target-first restricted-growth charts; unused marked-source rows/columns retained as full labels. Comparison matches complete target/projective-label orbits against a separate maximal-support C++ implementation. All sets over the 24 rows and 30 genuine native columns are integer bitmasks. Also export representative independent endpoint masks for final target relabel/dual checks."""
from pathlib import Path
import json,gzip,sys
from fractions import Fraction
from native_graph_k5_leftcore_rgs_orbits import orbit
p=Path(__file__).resolve().parent;t=p/'nativeGraph';z=t/'cal2';g=json.load((z/'leftCoreProof.json').open());src=json.load((t/'forced233699955_1.json').open())['S'];p0=json.load((t/'K5rank4_poly.json').open());H=p0['axes'];F=[i for i in p0['Xrows']if i not in {s[0]for s in p0['hinge_rows']}];hF=sum(1<<i for i in F);native={e:int(j)for j,e in g['match'].items()};other={F[f]:j for j,f in g['otherTrue']};Q=[sum(1<<i for i,y in zip(F,row)if any(Fraction(x)for x in y))for row in g['vertices']];su=[sum(1<<j for j,v in enumerate(r)if any(v))for r in src];sv=[sum(1<<i for i,r in enumerate(src)if any(r[j]))for j in range(30)];hiH=[sum(1<<i for i,v in enumerate(su)if not su[h]&~v)for h in H];flat=2**24-1;full=2**30-1;mem=lambda a:iterbits(a)
def iterbits(a):
 while a:b=a&-a;a^=b;yield b.bit_length()-1
closed={}
def restrict(a):
 f=a&hF
 if f not in closed:
  m=0
  for u in Q:
   if not u&~f:m|=u
  closed[f]=m
 return (flat^hF)|closed[f]
def solve(n,m,marks):
 E=[(i,n+j)for i in range(n)for j in range(m)]+[(k,)for k in range(n+m,9)];U=[flat^sum(1<<h for h in H)]*9+hiH.copy();V=[full]*9+[su[h]for h in H];uf=[0]*9+[1<<h for h in H];vf=[0]*9+[su[h]for h in H];active=[];un=[]
 for e,b in zip(E,marks):
  if b<0:un.append(e);continue
  for k in e:U[k]&=~(hF^Q[b]);vf[k]|=1<<native[b]
  if len(e)==1:uf[e[0]]|=Q[b]
  else:active.append((e,Q[b]))
 for _ in range(80):
  old=(*U,*V,*uf,*vf)
  for k in reversed(range(11)):
   for i in mem(uf[k]):V[k]&=su[i]
   for j in mem(vf[k]):U[k]&=sv[j]
   if uf[k]&~U[k]or vf[k]&~V[k]or not U[k]or not V[k]or(k<n+m and not(U[k]&hF)):return None
  # A row or column that must have two different true labels cannot be singly covered.
  for i in F:
   labs=[k for k in range(9)if U[k]>>i&1]
   if len(labs)<2:return None
   if len(labs)==2:
    for k in labs:uf[k]|=1<<i
  for j in range(30):
   b=1<<j;labs=[k for k in range(11)if V[k]&b]
   if len(labs)<2:return None
   if len(labs)==2:
    for k in labs:vf[k]|=b
   a=[k for k in labs if k<n];c=[k for k in labs if n<=k<n+m]
   if not a or not c:
    for k in a+c:V[k]&=~b
   else:
    if len(a)==1 and any(vf[k]&b for k in c):vf[a[0]]|=b
    if len(c)==1 and any(vf[k]&b for k in a):vf[c[0]]|=b
  for a in range(n):
   for b in range(n,n+m):c=restrict(U[a]|U[b]);U[a]&=c;U[b]&=c
  for a in range(n+m,9):U[a]&=restrict(U[a]);
  for (a,b),q in active:
   if q&~(U[a]|U[b]):return None
   uf[a]|=q&~U[b];uf[b]|=q&~U[a]
  for i,j in other.items():
   possible=[e for e in un if all(not(uf[k]>>i&1)and V[k]>>j&1 and U[k]&hF for k in e)]
   if not possible:return None
   common=set(possible[0]);
   for e in possible[1:]:common.intersection_update(e)
   for k in common:U[k]&=~(1<<i);vf[k]|=1<<j
  for i,s in enumerate(su):
   seen=once=0;ks=[k for k in range(11)if U[k]>>i&1]
   for k in ks:once=(once&~V[k])|(V[k]&~seen);seen|=V[k]
   if s&~seen:return None
   y=s&once
   if y:
    for k in ks:
     if y&V[k]:vf[k]|=y&V[k];uf[k]|=1<<i
  if old==(*U,*V,*uf,*vf):return list(map(list,zip(U[:9],V[:9],uf[:9],vf[:9])))
 raise ArithmeticError('nonconvergence')
if __name__=='__main__':
 n,m=map(int,sys.argv[1:]);C={};ct=0;traversed=0
 for f in sorted(z.glob(f'coldLeftE{n}{m}_*.dat.gz')):
  for l in gzip.open(f,'rt'):
   q=l.split();ms=int(q[0]);a,b,*M=map(int,q[2:]);assert(a,b)==(n,m);D=sorted(set(native)-set(M));M+=D+[-1]*(9-n-m-len(D));assert len(M)==n*m+9-n-m;u=solve(n,m,M);traversed+=1
   if u is not None:
    k=orbit(n,m,M);ct+=1;C.setdefault(k,(n,m,M,u))
 exp=[v for v in json.load((z/'leftAllSlotModels.json').open())if v[:2]==[n,m]];expected={orbit(n,m,q)for n,m,q,u in exp};assert set(C)==expected,(len(C),len(expected),set(C)-expected);(z/f'coldModels{n}{m}.json').write_text(json.dumps(list(C.values()),separators=(',',':')));print('PASS true full-width source closure',n,m,'every target-first chart',traversed,'remaining individual charts',ct,'all true orbits',len(C),'matches the other implementation; isolated slots included.',flush=True)
