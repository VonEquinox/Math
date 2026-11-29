"""Sufficient label lower bounds under actual non-full exception set D. Native cone exact DD in Q(phi); no symmetry requirement. LP only proposes integer weights; a separate direct integer inequality over every Gamma-supported maximal rectangle proves every admitted bound."""
from pathlib import Path
import subprocess,json,sys,itertools
import numpy as np
from scipy.sparse import csc_matrix,coo_matrix
from scipy.optimize import linprog
from native_graph_k5_rank4_local import null,V,p,t,O
from residual_screen import sign,sub,mul
from functools import lru_cache
dirs=t/'r4Missing';dirs.mkdir(exist_ok=True)
def reduce_masks(i,j,B,data):
 return
def gen_data(side):
 B=V[side];m=len(B);n=len(B[0]);AA=[];gr=[]
 for j in range(n):
  K=[i for i,r in enumerate(B)if r[j]==O]
  for w in null(list(zip(*(B[i]for i in K)))):
   a=[O]*m
   for i,u in zip(K,w):a[i]=u
   AA.append(a);gr.append(j)
 sup=[sum(1<<i for i,v in enumerate(c)if v!=O)for c in zip(*B)];inter={(1<<m)-1}
 for q in sup:inter|={z&q for z in list(inter)}
 cells=[(i,j)for i in range(m)for j in range(n)if sup[j]>>i&1];ids={v:i for i,v in enumerate(cells)};src=json.load((t/'forced233699955_1.json').open());J=src['columns'];K=json.load((t/'K5rank4_poly.json').open());ext=K['truecols'];ind=K['Xrows'];rows=[[tuple(z)for z in r]for r in K['matrix']];from residual_screen import div
 norm=lambda v:tuple(div(z,next(x for x in v if x!=O))for z in v);nor=list(map(norm,rows));G=[]
 for l in(p/'eleven_native/H3target.dat').open():
  g=list(map(int,l.split()));M=src['m']
  if sum(1<<g[j]for j in range(30)if M>>j&1)!=M:continue
  c=[ext.index(J.index(g[J[j]]))for j in ext];rp=[nor.index(norm([q[j]for j in c]))for q in rows];G.append(c if not side else rp)
 return B,m,n,AA,gr,sup,inter,cells,ids,G
def run(data,side,case):
 B,m,n,aa,gr,sup,inter,cells,ids,GG=data;om=set(case);A=[q for q,j in zip(aa,gr)if j not in om];cmd=f'{len(A)} {m}\n'+'\n'.join(' '.join(str(a)+' '+str(b)for a,b in r)for r in A)+'\n';o=subprocess.run(['/tmp/ico9sixpure/r4dd'],input=cmd,text=True,capture_output=True,check=True).stdout.split();nr,_,_,*sg=map(int,o);assert len(sg)==nr;R=set()
 for q in inter:
  U=0
  for r in sg:
   if r&~q==0:U|=r
  if U:W=sum(1<<j for j in range(n)if U&~sup[j]==0);R.add((U,W))
 R=sorted(R);source=sum(1<<j for j in case);rec=dirs/f's{side}d{source}.json';DEM=[];J=[];E=set()
 def mk(z,d,who):
  if(z,d)not in E:
   E.add((z,d));DEM.append((d,who));J.append(z)
 cm={e:sum(1<<k for k,(u,w)in enumerate(R)if u>>e[0]&1 and w>>e[1]&1)for e in cells}
 for e,z in cm.items():mk(z,1,e)
 for j in range(n):mk(sum(1<<k for k,(u,w)in enumerate(R)if w>>j&1),1,(-1,j))
 def lp():
  a=[];b=[]
  for j,z in enumerate(J):
   while z:k=z&-z;z^=k;a.append(j);b.append(k.bit_length()-1)
  M=coo_matrix((-np.ones(len(a)),(a,b)),shape=(len(J),len(R))).tocsr();res=linprog(np.ones(len(R)),A_ub=M,b_ub=-np.array([d for d,w in DEM]),bounds=(0,None),method='highs')
  assert res.success
  w=np.maximum(0,np.rint(-res.ineqlin.marginals*10**6).astype(np.int64))
  v=[0]*len(R);tot=0;pick=[]
  for a,(d,who),z in zip(w,DEM,J):
   if not a:continue
   a=int(a);tot+=a*d;pick.append([a,d,who])
   while z:k=z&-z;z^=k;v[k.bit_length()-1]+=a
  return res.fun,tot,max(v),pick
 whole=False;rh=[]
 for lv in range(4):
  fl,tot,mx,ww=lp();rh.append(round(fl,6))
  if tot>9*mx:whole=True;break
  if lv==0:
   for j in range(n):
    if j not in om:mk(sum(1<<k for k,(u,w)in enumerate(R)if w>>j&1),3,(-1,j))
  elif lv==1:
   for u,e in enumerate(cells):
    for f in cells[:u]:
     i,j=e;k,l=f
     if i==k or j==l or cm[e]&cm[f]==0:continue
     if sign(sub(mul(B[i][j],B[k][l]),mul(B[i][l],B[k][j])))>0:mk(cm[e]|cm[f],2,(*e,*f))
  elif lv==2:break
 print('R4 MISS',side,source,len(case),'Gamma rays/rectangles',len(sg),len(R),'LP chain',rh,'EXACT',tot,mx,'closed'if whole else'remains',flush=True)
 if whole:rec.write_text(json.dumps({'s':side,'d':source,'r':sg,'R':R,'w':ww,'sum':tot,'load':mx,'L':lv},separators=(',',':')))
if __name__=='__main__':
 side,hh,sh,mo=map(int,sys.argv[1:]);d=gen_data(side);B,m,n,aa,gr,sup,inter,cells,ids,G=d
 OX={}
 for z in itertools.combinations(range(n),hh):
  orb={tuple(sorted(g[j]for j in z))for g in G};k=min(orb);OX[k]=len(orb)
 print('all source unmarked = physically full; missing orbit counts',side,hh,len(OX),'raw',sum(OX.values()),flush=True)
 for i,case in enumerate(sorted(OX)):
  if i%mo==sh:run(d,side,case)
