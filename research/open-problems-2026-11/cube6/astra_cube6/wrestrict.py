from top import *
from symsearch import *
import itertools
def branchopt(k,a,g,lim=1,tt=150):
 p=P[a][0];y=target(k,p)
 if g is None:g=z7
 mg,os,oc=sysbuild([g]);tr=np.array([[1 if i in col else 0 for i in range(462)] for col in oc]).T
 groups=tuple(sorted(set((a,N[:3]+N[4:5],u) for a,N,u in top(k,p))))
 w=F@tr;ty=typeb[[c[0] for c in oc]]
 yW=W@y
 cc=np.array([len(c) for c in oc]);se=mg[0]*0
 b5=np.array([[sum(B[j][i]==5 for j in col) for col in oc] for i in range(7)])
 # row selection for each T index, orbits under group:
 ix=orbits(T,tran,[g]);wr=[o[0] for o in ix]
 qinds=[i for i in wr if len(T[i])==4]; pairs=[i for i in wr if len(T[i])==2];sixes=[i for i in wr if len(T[i])==6]
 tyM=np.array([cc*(ty==z) for z in [0,1,2,4]])
 short=[r[0] for r in os]
 for n5,N,u in groups:
  # explicit feasibility of incidence for 32 (as directed incidence) vs local 41/221.
  if N[2]==1 and sum(max(0,j) for j in u)==0 and sum(min(0,j) for j in u)==0:continue
  if not N[2] and any(-j<0 for j in u):continue
  if not N[2] and sum((-j)//2 for j in u)<N[3]:continue
  key=(n5,N)
  lower=np.zeros(len(oc));upper=(49*k+19)//20//cc
  for h,c in enumerate(oc):
   j=c[0]
   if ty[h]==0:
    coeff=n5[B[j].index(5)]
    if any(n5[B[jj].index(5)]!=coeff for jj in c):break
    lower[h]=upper[h]=coeff
   if ty[h] in (1,2,4):upper[h]=min(upper[h],N[{1:1,2:2,4:3}[ty[h]]]//len(c))
  else:
   zloc=(A@tr) if False else mg
   # Four-coordinate cuts expose the exact number of type-(2,1,1,1) columns per active Q via 24 lattice steps. An additional congruence modulo 8 isolates top types 5,41,32,221.
   high=(ty==0)|(ty==1)|(ty==2)|(ty==4)
   wh=w[np.array(qinds)]*high
   # degree 4 mod 8 for high types. degree 2 mod 8 for high+311 types only.
   # tighter integer model: introduce free integral quotients via extra columns
   klist=[(qr,8,high) for qr in qinds]
   if len(oc)<250:klist.extend((qr,8,high|(ty==3)) for qr in pairs)
   nd=len(klist);dold=len(oc)
   mat=np.vstack((mg,tyM,w[sixes],w[qinds],w[pairs],np.array([w[qr]*hh for qr,mo,hh in klist])))
   targ=np.r_[y[short],N,yW[sixes],yW[qinds],yW[pairs],np.array([yW[qr] for qr,mo,hh in klist])]
   dd=np.zeros((len(mat),nd),int);dd[-nd:,:]=np.diag([mo for qr,mo,hh in klist])
   mat=np.hstack((mat,dd));L=np.r_[lower,-np.full(nd,4*k)];U=np.r_[upper,np.full(nd,4*k)]
   res=milp(np.zeros(dold+nd),bounds=Bounds(L,U),integrality=np.ones(dold+nd),constraints=LinearConstraint(csc_matrix(mat),targ,targ),options=dict(time_limit=lim,mip_rel_gap=0))
   print(a,fmt(g) if g!=z7 else '1',n5,N,res.status,res.message,flush=True)
   if res.x is not None:
     xx=tr@np.rint(res.x[:dold]).astype(int);assert (A@xx==y).all()
     fn=path/f'cert-{k}-{a}-strong.json';fn.write_text(json.dumps({''.join(map(str,b)):int(nx) for b,nx in zip(B,xx) if nx}));print('FOUND',fn,flush=True);return
if __name__=='__main__':
 from smallsearch import fmt
 pa=argparse.ArgumentParser();pa.add_argument('--lim',type=float,default=15);pa.add_argument('k',type=int);pa.add_argument('spec',nargs='+');a=pa.parse_args()
 for s in a.spec:
  i,g=s.split('/');gg=cyc(*[tuple(int(x)-1 for x in gr) for gr in g.split('.')]);branchopt(a.k,int(i),gg,a.lim)
