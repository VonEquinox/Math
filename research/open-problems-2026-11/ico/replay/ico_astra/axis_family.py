"""Explore whole explicit two-parameter family, without modifying the canonical published candidate factors."""
from factor_survivor import *
from lift_axial import run as lift0
from check_half_upper import F,fs,P,vs,NT,roots,dot,div
from scipy.optimize import linprog

def prepare():
 S=S0();rr=json.loads((here/'axial_ratio_survivor.json').read_text());E,ij,Y,a,b,st=vars_eq(S,rr);G={v:sy.Integer(1)for v in Y if str(v).startswith('g')};X=[v for v in Y if v not in G];w=next(iter(sy.linsolve([z.subs(G)for z in E],X)));free=sorted(set().union(*(e.free_symbols for e in w)),key=str);sol={**G,**dict(zip(X,w))};AA=[[sy.simplify(v.subs(sol))for v in z]for z in a];BB=[[sy.simplify(v.subs(sol))for v in z]for z in b];Sg,J,FULL=lift0();B,C=393967375,72931325;RR=[i for i in range(32)if B>>i&1];CC=[j for j in range(30)if C>>j&1][1:];
 for k,(p,rs,cs) in enumerate(P):
  for sg in (1,-1):
   if RR==[i for i in range(32)if rs[i]*sg>=0] and sorted([0]+CC)==[j for j in range(30)if cs[j]*sg>=0]:break
  else:continue
  break
 ri=[i if rs[i]*sg>=0 else p[i]for i in range(32)];cj=[j if cs[j]*sg>=0 else p[32+j]for j in range(30)];hh=np.array([fl(F[f][1])for f in fs]);um=np.array([hh[i]/hh[ri[i]] for i in range(32)]);iw=[RR.index(i)for i in ri];jw=[CC.index(cj[j])for j in J];tailu=np.array([[fl(z)for z in a]for a,b in FULL[-2:]]);tailv=np.array([[fl(z)for z in b]for a,b in FULL[-2:]]);Sg=np.array([[fl(v)for v in row]for row in Sg])/hh[:,None];fa=sy.lambdify(free,AA,'numpy');fb=sy.lambdify(free,BB,'numpy')
 def ff(x,y):
  u=np.vstack([np.array(fa(x,y))[:,iw]*um,tailu]).T/hh[:,None];v=np.vstack([np.array(fb(x,y))[:,jw],tailv]);assert np.max(abs(Sg[:,J]-u@v))<1e-8;return u,v
 return ff,Sg,J

def grid():
 f,S,J=prepare();phi=(1+5**.5)/2;rows=[]
 for x in np.linspace(0,4*phi,7):
  for y in np.linspace(1,phi**2,7):
   u,v=f(x,y);a=np.hstack([u,1-S[:,[0]]]);res=linprog([0]*11+[-1.],A_eq=a,b_eq=np.ones(32),bounds=(0,None),method='highs');assert res.success;rows.append([x,y,-res.fun,np.linalg.matrix_rank(u),np.linalg.matrix_rank(v)])
 print('grid sizes',len(rows),'max fixed left threshold',max(z[2] for z in rows),'min',min(z[2]for z in rows),'rank pairs',set((r[3],r[4])for r in rows),flush=True)
 for row in rows:
  if row[0] in (0,4*phi) and row[1]in(1,phi**2):print('corner',row,flush=True)
 (here/'axis_family_scout.json').write_text(json.dumps([[float(v)for v in row]for row in rows])+'\n')
if __name__=='__main__':grid()
