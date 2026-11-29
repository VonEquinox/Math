"""Independent coarse K5 audit, no enumeration of twin-split faces: any marked split lives coordinatewise within the fixed balanced square height and in Gamma_D. For its contributions across a target, take every allowed partial-cone ray at once. This deliberately overshoots the true unions. All forced uncovered cells must be covered by <=4 Gamma_K labels. Uses purely 0-1 coverage, except optional sharper exact caps for the three known balanced heights."""
from polar_r2_three_line_five import *
from functools import reduce
def solve(K):
 K=tuple(K);A=K[-1];Q=square();R=next(x[3]for x in json.loads((h/'polar_r2_3line_cores5.json').read_text())if tuple(x[0])==K)
 E,Hc=__import__('polar_r2_three_line_four').catalog(K);m=len(E);rv=[];cv=[]
 for z,g in enumerate(Hc):
  ix=list(bits(g));rv+=[z]*len(ix);cv+=ix
 M=csr_matrix((np.ones(len(rv),dtype=np.int8),(rv,cv)),shape=(len(Hc),m));fn=h/f'polar_r2_3line_five_coarse_{A}.json';prior=json.loads(fn.read_text())if '--replay'in sys.argv else [];out=[]
 for ix,(P,n)in enumerate(R):
  fixed=[];twin=[];N=[]
  for j0,m0 in enumerate(P):
   if m0&15:v=Q[m0&15]
   else:
    adj=[t for t in P if t&16 and t&15]
    if not adj:v=[r[A]for r in S]
    else:
     p=Q[adj[0]&15];ts=max((div(w,S[i][A])for i,w in enumerate(p)if S[i][A]!=O),key=keyq);assert all(S[i][A]!=O or x==O for i,x in enumerate(p));v=[sub(mul(ts,r[A]),s)for r,s in zip(S,p)];assert all(sign(x)>=0 for x in v)
   supp=sum(1<<i for i,x in enumerate(v)if x!=O)
   if j0<3:fixed.append((v,raysupport(supp)));continue
   D=tuple(j for t,j in enumerate(K)if not(m0>>t&1));a=[(s,raysupport(s))for s in rr(D)if not(s&~supp)];u=sum(1<<e for e,(i,j)in enumerate(E)if any(s>>i&c>>j&1 for s,c in a));twin.append(u)
  Mtw=twin[0]|twin[1];scale={(j0,j):min((div(S[i][j],w)for i,w in enumerate(v)if w!=O),key=keyq)for j0,(v,c)in enumerate(fixed)for j in range(32)if c>>j&1}
  for e,(i,j)in enumerate(E):
   if Mtw>>e&1:continue
   high=sumq(mul(v[i],scale[z,j])for z,(v,c)in enumerate(fixed)if c>>j&1)
   if sign(sub(S[i][j],high))>0:N.append(e)
  if '--replay'in sys.argv:
   p=prior[ix];assert p['need']==N;w=np.zeros(m,dtype=np.int64)
   for a,x in p['w']:assert type(x)==int and x>=0;w[a]=x
  else:
   lp=linprog(-np.ones(len(N)),A_ub=M[:,N],b_ub=np.ones(len(Hc)),bounds=(0,None),method='highs');assert lp.success;w=np.zeros(m,dtype=np.int64);w[N]=np.rint(lp.x*10**7).astype(np.int64)
  dem=int(w[N].sum());cap=int((M@w).max());st=dem>4*cap;print('K',K,'marked family',ix,'coarse sufficient forced cells',len(N),'outer demand/cap',dem,cap,'budget4',st,flush=True);out.append({'need':N,'w':[[i,int(t)]for i,t in enumerate(w)if t],'dem':dem,'cap':cap})
  if '--replay'in sys.argv and (A,ix)in ((8,0),(8,1),(16,0)):assert st
 if '--replay'not in sys.argv:fn.write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
 for z in (8,16):solve((0,2,4,6,z))
