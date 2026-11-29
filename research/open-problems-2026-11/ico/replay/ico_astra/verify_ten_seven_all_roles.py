"""Independently enumerate native marked rectangles by intersecting vertex menus of individual cone extreme rays, the opposite Galois-lattice order to intersecting faces indexed by native marks. Verify all stored nonsymmetric role-specific weights on all rectangles, including newly exposed singleton menus."""
from ten_seven_role_quota import *
from gamma_fast_verify import A,B as zeros
from itertools import chain
import subprocess
@lru_cache(None)
def alt(d):
 rows=[r for j,r in enumerate(A)if j not in d];inp=' '.join(map(str,[len(rows),*(v for rr in rows for v in rr)]));o=list(map(int,subprocess.run(['/tmp/ico_gam_dd'],input=inp,check=True,text=True,capture_output=True).stdout.split()));n,mx,g,*rays=o;assert n==len(rays)==len(set(rays));bits=[sum(1<<j for j,ij in enumerate(zeros)if not(ij&r))for r in rays];full=(1<<30)-1;cc={full}
 for c in bits:
  cc|={v&c for v in cc if v&c}
 Z=set()
 for c in cc:
  R=0
  for r,v in zip(rays,bits):
   if not(c&~v):R|=r
  if R:
   S=sum(1<<j for j,t in enumerate(zeros)if not(t&R));assert S==c;Z.add((R,S))
 return Z
def verify():
 old=json.loads((h/'ten_seven_box_all.json').read_text());fd=h/'ten_seven_role_native';hist=Counter();least=None;example=None
 for i,(k,z)in enumerate((t for t in old.items()if t[1][0]=='open')):
  if not(fd/(k.replace(' ','_')+'.json')).exists():hist['pending']+=1;continue
  kt=list(map(int,k.split()));D=tuple(kt[:4]);P=list(zip(kt[4::2],kt[5::2]));F=tuple(sorted(kt));Z=alt(F);R=alt(D);pos=sum(1<<j for j,t in P);neg=sum(1<<t for j,t in P);old4=sum(1<<a for a in D);jj=pos|neg
  M=[(R,pos,neg|old4,1),(R,neg,pos|old4,1),*[(Z,(1<<i)|(1<<j),jj^((1<<i)|(1<<j)),2)for i,j in P],(Z,0,jj,3)];f=fd/(k.replace(' ','_')+'.json');v=json.loads(f.read_text());st=v['status'];w=[(E[i],F0)for i,q0 in v['w'] for F0 in [__import__('fractions').Fraction(q0)]];den=lcm(*(v.denominator for e,v in w)) if w else 1;w=[(c,int(x*den))for c,x in w];quota=[];wt=sum(x for c,x in w)
  for Z0,force,drop,mult in M:
   qq=[sum(x for(i,j),x in w if r>>i&1 and c>>j&1 and not (drop>>j&1))for r,c in Z0 if c&force==force and c&~drop];quota.append(None if not qq else max(qq)*mult)
  if st=='strict':
   assert wt>sum(quota);ratio=__import__('fractions').Fraction(wt,sum(quota));
   if least is None or ratio<least:least=ratio;example=(k,wt,quota)
  elif st=='none':assert None in quota
  hist[st]+=1
  if i%40==0:print('opposite real ray/target Galois lattice, reconstructed all labelled source roles',i,hist,flush=True)
 print('PASS alternate six labelled capacity menus and exact rational weights; census',hist,'least strict demand / summed true role capacity',least,'literal bottleneck',example,flush=True)
 if '--complete'in sys.argv:assert hist=={'strict':324} or sum(hist.values())==324 and not(hist.keys()-{'strict','none'})
if __name__=='__main__':verify()
