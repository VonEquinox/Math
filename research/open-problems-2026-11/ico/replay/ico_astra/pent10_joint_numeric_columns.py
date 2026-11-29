"""Couple all weighted observations of a SINGLE target COLUMN across a common nonnegative-height cone. We let different columns choose different height rays, an explicitly safe relaxation. If a candidate integer weight sum is D and every true label has max native contribution below D/10, the width-ten hypothesis is impossible. A floating small LP only proposes a vector of integer dyadic dual prices; all effective per-ray inequalities are rechecked with rigorous local reciprocal intervals."""
from pent10_numeric_capacity import *
from gamma_fast_verify import SS
from construct_ico import mul,sub,sign,fl,U as unit
from math import ceil
def run(d,replay=False):
 import numpy as np
 from scipy.optimize import linprog
 p=Ndir/('_'.join(map(str,d))+'.json');old=json.loads(p.read_text());w=dict(old['w']);W=sum(w.values());out=Ndir/('joint_'+'_'.join(map(str,d))+'.json');stored=json.loads(out.read_text())if replay else None;Jrec={};den=1<<40
 # Exact floor/ceil of 2^40 / a positive native slack.
 rec={}
 for e in keep:
  i,j=E[e];z=SS[i][j];t=int(den/fl(z));test=lambda q:sign(sub(mul(z,(q,0)),(den,0)))
  while test(t)>0:t-=1
  while test(t+1)<=0:t+=1
  rec[i,j]=(t,t+int(test(t)!=0))
 H=[row for i,row in enumerate(A)if i not in (*D0,*d)];inp=' '.join(map(str,[len(H),*(v for u in H for v in u)]))+'\n';rr=subprocess.run(['/tmp/ico_gamma_values','vectors'],input=inp,text=True,check=True,capture_output=True);L=[(r[0],r[1:])for l in rr.stdout.splitlines()[1:]if(r:=list(map(int,l.split())))and r[0]!=1];Y,n=catalog(d,True);assert len(L)==n;targets={(i,j):w.get(k,0)for k,p0 in enumerate(keep)for i,j in [E[p0]]};Q=4096;tomb=0;ret=0;over=0;price=0;bestRat=0;rawMax=0
 with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as td:
  coeff,_,_=build(d,Path(td)/'coeff',True);aa=np.zeros(len(keep),dtype=np.int64)
  for k,z in w.items():aa[k]=z
  base=coeff@aa;warn=[i for i,v in enumerate(base)if int(v)*10>=W*Q];print('joint native column initial budget, suspect faces',len(warn),'of',len(Y),'weight',W,flush=True);baseMax=max(int(x)for x in base)
  for t in warn:
   r,c=Y[t];I=[i for i in range(1,32)if r>>i&1];rays=[a for m,a in L if not(m&~r)];v0=int(base[t])
   if replay and str(t)not in stored['cert']:continue
   changes={}
   for j in range(30):
    if not(c>>j&1):continue
    if replay and str(j)not in stored['cert'][str(t)]:continue
    a=[targets[i,j]for i in I];prior=sum(z*int(coeff[t,kk])for kk,z in w.items()if E[keep[kk]][1]==j)
    if not prior:continue
    if not replay:
     mats=np.array([[row[i]/fl(SS[i][j])for i in I]for row in rays],float);b=mats@np.array(a)/1e6;lp=linprog(np.ones(len(I)),A_ub=-mats,b_ub=-b,bounds=(0,None),method='highs',options={'threads':1});assert lp.success
     y=[max(0,ceil(v*1e6*Q)+1)for v in lp.x]
    else:y=stored['cert'][str(t)][str(j)]
    assert all(v>=0 for v in y);accepted=True
    for row in rays:
     total=0
     for i,z0,y0 in zip(I,a,y):
      z=(y0-Q*z0)*row[i];t0,t1=rec[i,j];total+=z*(t0 if z>=0 else t1)
     if total<0:accepted=False;break
    if not accepted:
     assert not replay;continue
    if sum(y)>=prior:continue
    v0+=sum(y)-prior;changes[j]=y;price+=1
    if v0*10<W*Q:break
   if changes:Jrec[t]=changes
   if v0*10>=W*Q:over+=1
   base[t]=v0
  q=F(W*Q,int(max(base)));print('joint observations exact dyadic bounds',len(warn),'before',len(warn)-over,'strictly salvaged, remaining',over,'column prices',price,'old max',baseMax,'new',max(base),'score',q,float(q),flush=True)
  if not replay:out.write_text(json.dumps(dict(cert=Jrec,q=str(q),D=d),separators=(',',':'))+'\n')
  elif q>10:assert q>=F(stored['q'])
if __name__=='__main__':run(tuple(map(int,sys.argv[1:]))if sys.argv[1:]else(3,5,16,17,18,23,24,25,29))
