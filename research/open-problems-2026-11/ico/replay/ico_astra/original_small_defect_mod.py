"""Necessary finite-field sieve for every real four-parameter mixed-antipode original slope. Reduce only the selected exact face-span annihilator stack, never an assumed real-valued coordinate. Keep modular zero-defect chart as well; real nonzero defect may reduce to zero."""
from original_small_defect import *
from original_balanced_real import ref,ker
from polar_threelevel_pencils import mul,div,sub,add,sumq
from math import gcd,lcm
from itertools import product
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
def algebra():
 D,I,R,T,C=pre();A0=[[tuple([Q(x),Q(0)])for x in row]for row in A];H0=list(zip(*ker(A0)));Hd=list(zip(*ker([r for j,r in enumerate(A0)if j not in D])));cols=ref(SS)[0];P=[[row[j]for j in cols]for row in SS];ix=ref([list(p)+list(z)+list(x)for p,z,x in zip(P,H0,Hd)])[0];assert ix[:4]==[0,1,2,3]and len(ix)==8 and ix[-1]>=11
 X=[[u[i]for i in ix]for p,z,x in zip(P,H0,Hd)for u in[list(p)+list(z)+list(x)]];iv=ref(list(zip(*X)))[0];assert len(iv)==8
 qcoords={}
 for m,v,ds in R:
  V=[[Q(k),Q(0)]for k in v];col=[(a,b)for a,b in V];J,rr=ref([X[i]+[col[i]]for i in iv]);u=[r[-1]for r in rr];assert J==list(range(8))and all(sumq(mul(a,b)for a,b in zip(x,u))==vv for x,vv in zip(X,col));assert (ds==0)==(u[-1]==O);qcoords[m]=u[4:]
 algebra=[]
 for r,mask,pp,mm,rs in T:
  aa=ker([qcoords[m]for m,v,d in rs]);algebra.append((mask,pp,mm,aa,r))
 return (D,I,R,T,C),qcoords,algebra
def seq(p,ph):
 _,_,T=algebra();dr=[(0,)*i+(1,)+q for i in range(4)for q in product(range(p),repeat=3-i)];F=np.asarray(dr,dtype=np.int64);ds=[[set(),set()]for v in dr]
 def mod(l):
  den=lcm(*(x.denominator for a in l for x in a));z=[int(x*den)for a in l for x in a];g=gcd(*z);return [(a//g+ph*(b//g))%p for a,b in zip(z[::2],z[1::2])]
 for m,pp,mm,A0,r in T:
  d0=[mod(row)for row in A0];ok=np.all(F@np.asarray(d0,dtype=np.int64).T%p==0,axis=1)if d0 else np.ones(len(F),dtype=bool)
  for i in np.flatnonzero(ok):
   if pp:ds[i][0].add(m)
   if mm:ds[i][1].add(m)
 by=defaultdict(list)
 for i,(u,v)in enumerate(ds):by[(tuple(sorted(u)),tuple(sorted(v)))].append(i)
 print('mod',p,ph,'projective directions',len(dr),'distinct literal signed face systems',len(by),'sizes',Counter((len(c),len(d))for c,d in by),flush=True);return dr,ds,by
def main(p,ph,b,sec):
 from folded_nine_oracle import ca
 dr,ds,by=seq(p,ph);dest=h/f'original_twodef_{p}_{ph}_{b}';dest.mkdir(exist_ok=True)
 def check(t):
  C,ids=t;name=ids[0];rt=dest/f'{name}.json';ff=dest/f'{name}.gz';G,vc=cnf(C,b);data=f'p cnf {vc} {len(G)}\n'+''.join(' '.join(map(str,a))+' 0\n'for a in G);sha=hashlib.sha256(data.encode()).hexdigest()
  if rt.exists():
   x=json.loads(rt.read_text());assert x['ids']==ids and x['sha']==sha
   if x['code']in(10,20):return x['code'],len(ids)
  with tempfile.TemporaryDirectory(prefix='original2mod')as td:
   t=Path(td);f=t/'c';pr=t/'p';f.write_text(data);x=subprocess.run([ca,'-q','-t',str(sec),f,pr],capture_output=True);code=x.returncode
   if code==20:
    s=subprocess.run(['/tmp/ico_drattrim',f,pr],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in s;ff.write_bytes(gzip.compress(pr.read_bytes(),2))
   rt.write_text(json.dumps(dict(ids=ids,sha=sha,code=code))+'\n');print('result',name,len(ids),len(C[0]),len(C[1]),code,flush=True);return code,len(ids)
 with ThreadPoolExecutor(max_workers=4)as pool:R=list(pool.map(check,sorted(by.items(),key=lambda q:len(q[0][0])+len(q[0][1]))))
 c=Counter()
 for k,n in R:c[k]+=n
 print('PASS modular overgroup',c,flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
