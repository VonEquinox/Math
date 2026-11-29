"""Use floating LP only for discovering rational witnesses. Every primal and dual subsequently checked with exact arithmetic on *all* genuine maximal-row signatures. The viewer/checker needs no optimizer."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,numpy as np
from scipy.optimize import linprog
from geometry import geometry
p=Path(__file__).resolve().parent;K,mult,C=geometry(sys.argv[1]);col=list(C);B=np.array(col,dtype='int64').T;R={};I=set()
def val(a,x):return sum(x*y for x,y in zip(a,yvec(x))) if False else sum(w*m for w,m in zip(a[:-1],mult[:-1]))+a[-1]*x
def solve(t):
 if t in R:return R[t]
 d=mult[:-1]+[t];z=linprog(np.ones(len(col)),A_ub=-B,b_ub=-np.array([float(x)for x in d]),bounds=(0,None),method='highs')
 assert z.success;t0=lambda x:F(float(x)).limit_denominator(1000000);up=[(int(j),t0(z.x[j]))for j in np.where(z.x>1e-8)[0]];y=[t0(x)for x in -z.ineqlin.marginals];v=sum(u for i,u in up)
 assert min(y)>=0 and all(sum(u*a for u,a in zip(y,c))<=1 for c in col)
 assert all(sum(u*col[i][s]for i,u in up)>=bb for s,bb in enumerate(d))and min(u for i,u in up)>0
 assert v==val(y,t)
 R[t]=(y,v,up);print('t',t,'optimum',v,'dual line',val(y,0),'+',y[-1],'t',flush=True);return R[t]
def rec(a,b):
 A,fa,_=solve(a);B,fb,_=solve(b)
 if val(A,b)==fb:I.add((a,b,tuple(A)));return
 if val(B,a)==fa:I.add((a,b,tuple(B)));return
 t=(val(A,0)-val(B,0))/(B[-1]-A[-1]);assert a<t<b
 solve(t);rec(a,t);rec(t,b)
rec(F(0),F(62));assert R[F(62)][1]==62
data={'classes':K,'sizes':mult,'points':{str(t):{'value':str(v),'primal':[[C[col[i]][0],list(C[col[i]][1]),str(w)]for i,w in up]}for t,(y,v,up)in sorted(R.items())},'intervals':[[str(a),str(b),[str(u)for u in y]]for a,b,y in sorted(I)]};(p/'certificate.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
for a,b,y in sorted(I):print('exact interval',a,b,'formula',val(y,0),'+',y[-1],'t','dual',','.join(map(str,y)))
