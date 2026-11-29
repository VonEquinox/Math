from original_four_double_endpoints import *
from gamma_dd_census import catalog,subprocess
from original_small_extreme_setup import norm
from math import gcd
def mk(d):
 k='_'.join(map(str,d));X,I=setup(d);Y,n,_=catalog(d,'/tmp/ico_gam_dd_rank');a=[A[j]for j in I];f=' '.join(map(str,[len(a),*(x for r in a for x in r)]))+'\n';n2,_,_,*v=map(int,subprocess.run(['/tmp/ico_gdd_coords'],input=f,text=True,capture_output=True,check=True).stdout.split());assert n==n2 and len(v)==33*n
 q={};ix=ref(list(zip(*X)))[0];ds={}
 for i in range(n):
  m,*vv=v[i*33:i*33+33];t=[(Fr(z),Fr(0))for z in vv];jj,b=ref([X[i]+[t[i]]for i in ix]);w=[r[-1]for r in b];assert len(jj)==9 and all(sumq(mul(x,y)for x,y in zip(r,w))==v0 for r,v0 in zip(X,t));q[m]=tuple(w[4:]);ds[m]=sum(x*y for x,y in zip(A[d[0]],vv))
 L=[];hist={}
 for m,col in Y:
  uu=[j for j in I if col>>j&1]
  if len(uu)<=1:continue
  raw={q[b]for b in q if not b&~m};sg=[ds[b]for b in q if not b&~m]
  if not any(sg):continue
  assert all(any(x!=O for x in z)for z in raw)
  basis=[]
  for z in sorted(raw):
   if not basis or len(ref(basis+[z])[0])>len(basis):basis.append(z)
  dd=len(basis);cmp=[]
  for i in range(5):
   e=tuple((Fr(int(i==j)),Fr(0))for j in range(5))
   if len(ref(basis+cmp+[e])[0])>dd+len(cmp):cmp.append(e)
  assert len(cmp)+dd==5;K=ker(basis);L.append(f'{dd} {len(raw)} {len(K)}');L+=[' '.join(map(str,ints(z)))for z in [*sorted(raw),*cmp,*K]];hist[dd]=hist.get(dd,0)+1
 (h/f'original_double_{k}_cones.dat').write_text(str(sum(hist.values()))+'\n'+'\n'.join(L)+'\n');print('complete actual shareable signed contact cones',d,hist,flush=True)
if __name__=='__main__':mk(tuple(map(int,sys.argv[1].split('_'))))
