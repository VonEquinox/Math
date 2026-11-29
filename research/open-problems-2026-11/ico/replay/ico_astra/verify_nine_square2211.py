"""Independent cover proof: all native chords meet at true exterior or ideal poles (algebraic Q(phi)); directed 257-square-pole product reduced by the genuine 120 physical symmetries alone, direct stress rank on the complete 3/5 omissions. Second DD routine and integer role counts. No cached external-pole or pair table used."""
import sys,os
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from verify_nine_triangle_roles import G,build,Odir,div,U,O,sub,mul,sign,add,rect,bit,E,json,Fraction,combinations,defaultdict,Counter
from nine_four_split_stress import Krows
from functools import lru_cache
from math import gcd,lcm
def make():
 V,_=build();ch=list(combinations(range(30),2));hits=defaultdict(set)
 def normal(point):
  pivot=next(a for a in point if a!=O);return tuple(div(a,pivot)for a in point)
 dirs=[tuple(sub(v,u)for u,v in zip(V[i],V[j]))for i,j in ch]
 for r,(a,b) in enumerate(ch):
  e=dirs[r]
  for s,(c,d) in enumerate(ch[:r]):
   if len({a,b,c,d})<4:continue
   t=dirs[s];x=V[a];u=V[c];diff=[sub(w,z)for z,w in zip(x,u)];ij=next(((i,j,delta)for i,j in ((0,1),(0,2),(1,2))if(delta:=sub(mul(e[i],t[j]),mul(e[j],t[i])))!=O),None)
   if ij is None:key=normal(e+(O,))
   else:
    i,j,det=ij;alpha=div(sub(mul(diff[i],t[j]),mul(diff[j],t[i])),det)
    if sign(alpha)>=0 and sign(sub(U,alpha))>=0:continue
    beta=div(sub(mul(diff[i],e[j]),mul(diff[j],e[i])),det)
    X=tuple(add(v,mul(alpha,k))for v,k in zip(x,e))
    if any(p!=add(w,mul(beta,k))for p,w,k in zip(X,u,t)):continue
    key=normal(X+(U,))
   hits[key].update(((a,b),(c,d)))
 W={tuple(sorted(v))for v in hits.values()if len(v)>=3};assert Counter(map(len,W))=={3:140,4:30,5:72,13:15}
 return sorted(W)
def norm(s,c,d,e,f):
 return tuple(sorted(s)),*sorted((tuple(sorted(c)),tuple(sorted(d)))),tuple(sorted(e)),f
def ranks():
 from sympy import Matrix
 K=Krows();R={}
 for n in(3,5):
  P=range(30);seen=set()
  for q in combinations(P,n):
   if q in seen:continue
   mat=Matrix([K[j]for j in q]).T;N=mat.nullspace();ok=bool(N)and all(any(u[i]for u in N)for i in range(n));orb={tuple(sorted(p[j]for j in q))for p in G};seen|=orb
   for t in orb:R[t]=ok
 return R
def experiment():
 P=make();ix={v:i for i,v in enumerate(P)};act=[[ix[tuple(sorted(tuple(sorted((g[x],g[y])))for x,y in p))]for p in P]for g in G];R=ranks();seen=set();src=set()
 perms=[]
 for p in P:
  f={}
  for x,y in p:f[x]=y;f[y]=x
  perms.append(f)
 for ia,A in enumerate(P):
  if len(A)<4:continue
  a=perms[ia]
  for ib,B in enumerate(P):
   if (ia,ib) in seen:continue
   seen|={(g[ia],g[ib])for g in act};b=perms[ib];square=set()
   for x in a.keys()&b.keys():
    y,z=a[x],b[x]
    if y in b and z in a and b[y]==a[z]and len({x,y,z,b[y]})==4:square.add(frozenset([x,y,z,b[y]]))
   for q in square:
    for e in B:
     if q&set(e):continue
     fs=[i for i in range(30)if i not in q and i not in e and R[tuple(sorted((*e,i)))]]
     for c,d in combinations(A,2):
      if (set(c)|set(d))&(set(e)|q):continue
      for f in fs:
       if f in c or f in d or not R[tuple(sorted((*c,*d,f)))]:continue
       t=norm(q,c,d,e,f);src.add(min(norm([g[i]for i in q],[g[i]for i in c],[g[i]for i in d],[g[i]for i in e],g[f])for g in G))
 print('fresh full exact native pole table',len(P),'physical moment/marked source orbits',len(src),flush=True);assert len(src)==306;return src
def audit(row,z):
 s,c,d,e,f=row;A=tuple(sorted((*e,f)));B=tuple(sorted((*c,*d,f)));H=tuple(sorted((*c,*d,*e,f)));D=tuple(sorted((*s,*H)));w={tuple(E[i]):Fraction(r)for i,r in z['w']};assert all(q>0 for q in w.values());den=lcm(*(r.denominator for r in w.values()));ws=[(u,i,int(q*den))for (u,i),q in w.items()];caps=[]
 for cone,yes,no in ((A,(),A),(B,(),B),(H,s,(*c,*d,*e)),(D,(),s)):
  y=bit(yes);n=bit(no);cc=[(r,t&~n)for r,t in rect(cone)if not(y&~t)and t&~n]
  if not cc:
   assert z['st']=='none';return
  caps.append(max(sum(q for u,i,q in ws if r>>u&t>>i&1)for r,t in cc))
 assert z['st']=='strict';assert sum(q for _,_,q in ws)>2*caps[0]+2*caps[1]+caps[2]+6*caps[3]
def main():
 naive=json.loads((Odir/'square2211_native.json').read_text());canonical=lambda v:(tuple(v[0]),tuple(v[1]),tuple(v[2]),tuple(v[3]),v[4])
 if len(sys.argv)==1:
  src=experiment();assert src==set(map(canonical,naive));print('PASS all 306 did not use the first proof pole table or pole-pair reducer',flush=True);return
 k,n=map(int,sys.argv[1:]);C=Counter()
 for i,row in enumerate(naive):
  if i%n!=k:continue
  z=json.loads((Odir/'square2211_quota'/f'{i}.json').read_text());assert z['r']==row;audit(canonical(row),z);C[z['st']]+=1
 print('PASS independent labelled eleven-role demand, second exact DD, tested',C,flush=True)
if __name__=='__main__':main()
