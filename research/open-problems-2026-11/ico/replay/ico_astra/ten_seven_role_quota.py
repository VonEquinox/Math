"""Six labelled budgets for eleven genuine original generators after fixing a physical K2,3 and the four genuine transverse singles. Include only TRUE forced column marks. An allowed row/column rectangle can be enlarged before forbidden columns are deleted; this loses conditions, so exact real feasibility implies the capacitated covering relaxation."""
from ten_seven_three_pair_box import h,Counter,combinations,F,lcm,json,np,sys,linprog
from gamma_dd_census import E,catalog
from scipy.sparse import csr_matrix,hstack,vstack
from functools import lru_cache
from pathlib import Path
@lru_cache(None)
def cat(d):return catalog(d,'/tmp/ico_gam_dd_rank')[0]
def menus(D,P):
 T=tuple(sorted([*D,*(v for p in P for v in p)]));Y=cat(T);R=cat(D);dd=sum(1<<j for j in D);H=[sum(1<<q[i]for q in P)for i in(0,1)];Z=[sum(1<<i for i in p)for p in P];allh=H[0]|H[1];G=[]
 def menu(A,must,not0):
  U={(r,c&~not0)for r,c in A if not(must&~c)and c&~not0}
  return sorted(U)
 for i in range(2):G.append(menu(R,H[i],H[1-i]|dd))
 for q in Z:G.append(menu(Y,q,allh&~q))
 G.append(menu(Y,0,allh));return G
def weight(G,ms):
 if not all(G):return [],'none'
 ne=len(E);y=[];xs=[]
 for k,g in enumerate(G):
  for r,c in g:
   ii=[i for i,(f,j)in enumerate(E)if r>>f&c>>j&1];xs.extend([len(y)]*(len(ii)+1));y.append((k,ii))
 aa=[];bb=[]
 for k,J in y:aa.extend([*J,ne+k]);bb.extend([-1]*len(J)+[1])
 xs=[];ii=0
 for k,J in y:xs.extend([ii]*(len(J)+1));ii+=1
 B=csr_matrix((bb,(aa,xs)),shape=(ne+len(G),len(y)));B=hstack([B,np.r_[np.ones(ne),np.zeros(len(G))][:,None]],format='csr');p=linprog([0]*len(y)+[-1],A_ub=B,b_ub=[0]*ne+ms,bounds=(0,None),method='highs');assert p.success
 if -p.fun>=1-1.e-8:return [],'open'
 w=[(i,F(float(-q)).limit_denominator(10**6))for i,q in enumerate(p.ineqlin.marginals[:ne])if q< -1.e-10];return w,'strict'
def audit(G,ms,w):
 d=lcm(*(a.denominator for i,a in w));p=[(E[i],int(d*a))for i,a in w];assert all(a>0 for e,a in p);qs=[max(sum(a for (i,j),a in p if r>>i&c>>j&1)for r,c in gg)for gg in G];return sum(a for e,a in p),sum(n*q for n,q in zip(ms,qs)),qs
def run(all0=False,rev=False):
 Z=json.loads((h/('ten_seven_box_all.json'if all0 else'ten_seven_box_open.json')).read_text());fd=h/'ten_seven_role_native';fd.mkdir(exist_ok=True);ct=Counter();N=sum(v[0]=='open'for v in Z.values())
 for i,(key,st)in enumerate((t for t in Z.items()if t[1][0]=='open')):
  z=tuple(map(int,key.split()));D=z[:4];P=tuple(zip(z[4::2],z[5::2]));G=menus(D,P);M=[1,1,2,2,2,3];f=fd/(key.replace(' ','_')+'.json')
  if f.exists():
   old=json.loads(f.read_text());w=[(i,F(q))for i,q in old['w']];status=old['status']
  else:
   w,status=weight(G,M)
  if status=='strict':
   a,b,q=audit(G,M,w);assert a>b
  elif status=='none':assert not all(G)
  if not f.exists():f.write_text(json.dumps({'status':status,'w':[(i,str(q))for i,q in w]},separators=(',',':'))+'\n')
  ct[status]+=1;print('role quota',i+1,'/',N,'status',status,'physical',key,'menu sizes',list(map(len,G)),flush=True)
 print('PASS six budgets exclusive genuine original labels, K23 plus four actual singles, independent exact all Γ rectangles;',ct,flush=True)
if __name__=='__main__':run('--all'in sys.argv)
