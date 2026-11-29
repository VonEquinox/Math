"""Exact signed component capacities for the last 2+3 noncalibrated right profiles. In each of the two genuinely disturbed interpolation blocks the defect direction has a nonzero signed pivot; all of the two minority labels see the same sign and all three majority labels see its opposite. Choosing a pivot is a disjunction, never imposing a sign on any optional matrix entry."""
from native_graph_k5_cal1_quota import *
from itertools import product
from residual_screen import dot
def values(E):
 eq=[r for j,r in enumerate(A)if not E>>(j//2)&1];s=f'{len(eq)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in row)for row in eq)+'\n';rows=subprocess.run(['/tmp/ico9sixpure/r4dd','vectors'],input=s,capture_output=True,text=True,check=True).stdout.splitlines();J=[j for j in range(20)if E>>(j//2)&1];vals={}
 for line in rows[1:]:
  x=line.split();v=[tuple(map(F,x[j:j+2]))for j in range(1,len(x),2)];vals[int(x[0])]=[dot(A[j],v)for j in J]
 return vals

def signedfamily(E,sector):
 # Partition into four closed orthants in each two-dimensional facet quotient, with genuinely nonzero sum. Each necessary sign on actual sums can conservatively be tested separately in the compatible extreme rays.
 s=vs[E];TT=ZC[E][1];ph=[[],[]];sb=[[(1 if j<2 else -1),(1 if not(j&1)else -1)]for j in sector]
 for r in TT:
  V=[v for ms,v in s.items()if not ms&~r[1]]
  for i in (0,1):
   po=1-2*i
   if all(all(any(po*sg*sign(v[2*k+d])>=0 for v in V)for d,sg in enumerate(w))and any(sign(tuple(po*(w[0]*q+w[1]*u)for q,u in zip(v[2*k],v[2*k+1])))>0 for v in V)for k,w in enumerate(sb)):ph[i].append(r)
 return ph

def solve(E,sec):
 C,U=ZC[E];pos,neg=signedfamily(E,sec);groups=[C,pos,neg];nds=[4,2,3];R=sum(groups,[]);CM=bitmem(R);Hown=bitmem(hinge);zz=[];DEM=[];seen=set()
 def mk(ms,d,e):
  if d<=0 or(ms,d)in seen:return
  zz.append(ms);DEM.append((d,e));seen.add((ms,d))
 for i,e in enumerate(C0):mk(CM[i],1-Hown[i].bit_count(),e)
 for i in fixed:mk(sum(1<<k for k,(a,b)in enumerate(R)if a>>i&1),2,(-1,i))
 pr={};
 for e,f in P2:
  d=2-(Hown[e]|Hown[f]).bit_count()
  if d>0:pr[CM[e]|CM[f],d]=(e,f)
 n=len(R);L=len(nds);start=np.cumsum([0]+list(map(len,groups)))
 for step in range(20):
  I=[];J=[];D=[];n0=len(zz)
  for i,ms in enumerate(zz):
   m=ms
   while m:b=m&-m;m^=b;I.append(i);J.append(b.bit_length()-1);D.append(-1.)
  for u,g in enumerate(groups):
   for k in range(start[u],start[u+1]):I.append(n0+u);J.append(k);D.append(1.)
   I.append(n0+u);J.append(n);D.append(-float(nds[u]))
  pp=coo_matrix((D,(I,J)),shape=(n0+L,n+1)).tocsr();sol=linprog(np.r_[np.zeros(n),1.],A_ub=pp,b_ub=-np.array([d for d,e in DEM]+[0]*L),bounds=(0,None),method='highs');assert sol.success
  W=np.rint(-sol.ineqlin.marginals[:n0]*10**6).astype(np.int64);load=[0]*n;dem=0;witness=[]
  for (d,e),w,ms in zip(DEM,W,zz):
   if w:
    w=int(w);assert w>=0;dem+=w*d;witness.append((w,d,e));m=ms
    while m:b=m&-m;m^=b;load[b.bit_length()-1]+=w
  lim=[max(load[a:b])for a,b in zip(start,start[1:])];bc=sum(a*b for a,b in zip(lim,nds))
  if dem>bc:
   (c/f'{E}_{sec[0]}_{sec[1]}.signed.json').write_text(json.dumps({'E':E,'sec':sec,'counts':list(map(len,groups)),'w':witness,'limits':lim,'demand':dem},separators=(',',':')));print('SIGNED PASS',E,sec,list(map(len,groups)),dem,'>',bc,'cost',step,flush=True);return True
  act=[(1<<j,v)for j,v in enumerate(sol.x[:n])if v>1e-8];cur=[]
  for (ms,d),(e,f)in pr.items():
   if(ms,d)in seen:continue
   v=sum(y for z,y in act if z&ms)
   if v<d-1e-7:cur.append((v/d,ms,d,e,f))
  if not cur:print('SIGNED OPEN',E,sec,list(map(len,groups)),sol.fun,flush=True);return False
  for _,ms,d,e,f in sorted(cur)[:70]:mk(ms,d,(*C0[e],*C0[f]))
if __name__=='__main__':
 E,sh,mo=map(int,sys.argv[1:]);vs={E:values(E)};K0=json.load((c/f'{E}.cone.json').open());ZC={E:([tuple(q)for q in K0['c']],[tuple(q)for q in K0['u']])};assert set(vs[E])==set(K0['rays']);J=list(product(range(4),repeat=2))
 for i,sec in enumerate(J):
  if i%mo==sh:solve(E,sec)
