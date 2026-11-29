"""Fast exact true-column-value strengthening of an existing sparse rational rectangle dual on the original shore.
A numerical column LP only proposes nonnegative dual costs; every improvement is checked on all exact rays in Q(phi)."""
from gamma_dd_census import here,A,B,E,SS,F,catalog,audit,Counter,lcm
from residual_screen import div
from construct_ico import add,mul
from positive_orbits import G
from refined_cnf import sign,O
from functools import lru_cache
from scipy.optimize import linprog
from math import sqrt,ceil
import json,sys,subprocess,numpy as np
def run(D,replay=False):
 k=len(D);name='_'.join(map(str,D));data=here/f'gamma{k}_value_certificates';data.mkdir(exist_ok=True);f=data/(name+'.json');src=json.loads((here/f'gamma{k}_dd_certificates'/(name+'.json')).read_text())
 a=[r for j,r in enumerate(A)if j not in D];inp=' '.join(map(str,[len(a),*(x for r in a for x in r)]))+'\n';ls=subprocess.run(['/tmp/ico_gamma_values','vectors'],input=inp,text=True,capture_output=True,check=True).stdout.splitlines();N,m,p,*rs=map(int,ls[0].split());L=[]
 for i,l in enumerate(ls[1:]):
  s,*v=map(int,l.split());assert s==rs[i]and s==sum(1<<i for i,x in enumerate(v)if x);L.append(v)
 Y,N1,m=catalog(D,'/tmp/ico_gamma_values');assert N==N1
 if replay:XX=json.loads(f.read_text());assert XX['type']=='orig-ray-cell-price';evidence=XX['caps'];mode=XX.get('weightmode','ordinary')
 else:evidence={};mode='ordinary'
 xx=[(i,F(q))for i,q in src['w']];q=audit(Y,xx);assert q==F(src['q'])
 G0=[g for g in G if {g[32+j]for j in D}==set(D)];I={p:i for i,p in enumerate(E)};w0=[F(0)]*len(E)
 for i,w in xx:
  for g in G0:t,j=E[i];w0[I[g[t],g[32+j]]]+=w/len(G0)
 den=lcm(*(q.denominator for q in w0));den=(1000000//den)*den if den<=1000000 else 1000000;w=[[0]*30 for i in range(32)]
 for (i,j),t in zip(E,w0):w[i][j]=int(t*den)
 demand=sum(map(sum,w));wcol=[[i for i in range(32)if w[i][j]]for j in range(30)];M=0;gN=0;checks=0;raised=0;fit=0
 @lru_cache(None)
 def rat(i,j):return div((1,0),SS[i][j])
 @lru_cache(None)
 def ff(i,j):
  u,v=rat(i,j);return float(u)+float(v)*(1+sqrt(5))/2
 mat=np.asarray(L)
 for z0,(R,C)in enumerate(Y):
  rows=[i for i in range(32)if R>>i&1];js=[j for j in range(30)if C>>j&1];srcs=[i for i,rs0 in enumerate(rs)if not(rs0&~R)];val=sum(w[i][j]for j in js for i in rows);key=str(z0)
  # Trivial prices b=w are ALWAYS an exact certificate, and also cap any single numerical factor at this rectangle's charged full mask.
  if replay and key not in evidence or not replay and (val==0 or val*11<demand or val<=M):M=max(M,val);continue
  costs=[];event={};gN+=1;mm=mat[np.ix_(srcs,rows)]
  for j in js:
   W=[w[i][j]for i in rows];Y0=sum(W);z=Y0
   if not Y0:costs.append(0);continue
   if replay:
    cand=[(int(i),b)for i,b in evidence[key].get(str(j),[])]
   else:
    nM=mm*np.asarray([ff(i,j)for i in rows])[None,:];V=nM@np.asarray(W)
    if len(srcs)==1:
     ai=int(np.argmax(nM[0]));cand=[(ai,int(ceil(V[0]/nM[0,ai])))]
    else:
     sol=linprog(-V,A_ub=nM.T,b_ub=np.ones(len(rows)),bounds=(0,None),method='highs');assert sol.success;cand=[(i,int(ceil(b-1e-8)))for i,b in enumerate(-sol.ineqlin.marginals)if b>1e-8]
   if cand and sum(b for i,b in cand)<Y0:
    def check(vals):
     P=[-t for t in W]
     for i,b in vals:assert 0<=i<len(P)and type(b)==int and b>=0;P[i]+=b
     for s in srcs:
      h=O
      for i,aa in enumerate(P):
       c=aa*L[s][rows[i]]
       if c:u,v=rat(rows[i],j);h=add(h,(c*u,c*v))
      if sign(h)<0:return False
     return True
    ok=check(cand)
    if not ok and not replay:cand=[(i,b+1)for i,b in cand];ok=check(cand)
    if replay:assert ok
    if ok and sum(b for i,b in cand)<Y0:z=sum(b for i,b in cand);event[str(j)]=cand;checks+=len(srcs)
   costs.append(z)
  vv=sum(costs);M=max(M,vv)
  if vv<val and not replay:evidence[key]=event
  if vv<val:raised+=1
 bound=F(demand,M);record={'type':'orig-ray-cell-price','D':D,'demand':demand,'max':M,'q':str(bound),'caps':evidence}
 if not replay:f.write_text(json.dumps(record,separators=(',',':'))+'\n')
 else:assert demand==XX['demand']and M==XX['max']
 print('P exact stored-weights true Γ-ray capacities',name,'old',q,'new',bound,'strict',bound>11,'max/min',M,demand,'improved face prices',raised,'exact ray checks',checks,flush=True)
if __name__=='__main__':run([int(x)for x in sys.argv[1:]if x!='replay'],'replay'in sys.argv)
