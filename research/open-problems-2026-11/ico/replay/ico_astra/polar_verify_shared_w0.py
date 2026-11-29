"""Exact rational/golden multicolumn capacity: integer original-cell charges and nonnegative integer per-face column duals. Every dual inequality is checked on each exact Q(phi) extreme ray. In replay no LP is used."""
from polar_value_capacity import pre,G,S,here,physical
from refined_cnf import O,sign
from construct_ico import add,sub,mul
from residual_screen import div
from fractions import Fraction as Q
from functools import lru_cache
from scipy.optimize import linprog
import json,numpy as np,sys
def main(D,replay=False,table=False):
 name='slopew0_'+('_'.join(map(str,D))if D else 'full');sizes,T,rs,V=pre(D);file=here/f'polar_value_exact_{name}.json';data=json.loads(file.read_text())if replay else None
 # Simultaneous H3 symmetries preserve source S itself, and every exposed ray up to its harmless positive normalization.
 G0=[g for g in G if {g[j]for j in physical(D)}==set(physical(D))];ix={r:i for i,r in enumerate(rs)}
 for g in G0:
  assert all(S[i][j]==S[g[32+i]][g[j]]for i in range(30)for j in range(32))
  for k,r in enumerate(rs):
   h=0
   for i in range(30):
    if r>>i&1:h|=1<<g[32+i]
   l=ix[h];i=(r&-r).bit_length()-1;ratio=div(V[l][g[32+i]],V[k][i]);assert sign(ratio)>0
   for i in range(30):
    if r>>i&1:assert mul(ratio,V[k][i])==V[l][g[32+i]]
 if replay:w=data['w'];scale=data['wscale']
 else:
  X=json.loads((here/'polar_value_exact_full.json').read_text());scale=X['wscale'];todo={(i,j)for i in range(30)for j in range(32)if S[i][j]!=O};src={};jj=0
  while todo:
   i,j=min(todo);orb={(g[32+i],g[j])for g in G};assert orb<=todo;todo-=orb
   for e in orb:src[e]=X['w'][jj]
   jj+=1
  assert jj==len(X['w']);todo=set(src);w=[]
  while todo:
   i,j=min(todo);orb={(g[32+i],g[j])for g in G0};assert orb<=todo and all(src[e]==src[i,j]for e in orb);todo-=orb;w.append(src[i,j])
 assert all(isinstance(t,int)and t>=0 for t in w);demand=sum(t*n for t,n in zip(w,sizes));evidence=[];maximum=0;nr=0;duals=0
 @lru_cache(None)
 def rat(k,i,j):return div(V[k][i],S[i][j])
 for i0,(r,c,J)in enumerate(T):
  total=0;ev=[]
  for j0,(mult,j,idx,rows,M,oo)in enumerate(J):
   targ=[w[i]for i in oo]
   if replay:
    y=[0]*len(rows)
    for i,v in data['caps'][i0][j0]:y[i]=v
   else:
    C=M@np.asarray(targ,dtype=float)
    if max(targ)==0:y=[0]*len(rows)
    elif len(idx)==1:
     y=[0]*len(rows);at=int(np.argmax(M[0]));y[at]=int(np.ceil(C[0]/M[0,at]))+1
    else:
     sc=max(1.,float(np.max(np.abs(C))));q=linprog(-C/sc,A_ub=M.T,b_ub=np.ones(len(rows)),bounds=(0,None),method='highs');y=([int(np.ceil(v))+1 if v>1.e-8 else 0 for v in -q.ineqlin.marginals*sc] if q.success else list(targ))
   def valid():
    for k in idx:
     q=O
     for t,i in enumerate(rows):
      a=y[t]-targ[t]
      if a and rs[k]>>i&1:
       u,v=rat(k,i,j);q=add(q,(a*u,a*v))
     if sign(q)<0:return False
    return True
   assert all(isinstance(v,int)and v>=0 for v in y)
   if not replay and not valid():y=[v+2 for v in y]
   assert valid(),(D,r,c,j,idx);duals+=1;nr+=len(idx);total+=mult*sum(y);ev.append([[i,v]for i,v in enumerate(y)if v])
  maximum=max(maximum,total);evidence.append(ev)
 assert maximum>0;bound=Q(demand,maximum)
 if not replay:file.write_text(json.dumps({'drop':D,'wscale':scale,'w':w,'caps':evidence,'demand':demand,'max':maximum,'bound':str(bound)},separators=(',',':'))+'\n')
 else:assert maximum==data['max']and demand==data['demand']and str(bound)==data['bound']
 if table:
  # Distribute proven per-column dual prices to actual faces/columns. This simply reuses verified simultaneous target symmetries.
  allE={(i,j)for i in range(30)for j in range(32)if S[i][j]!=O};dcol=[0]*32;idx=0
  while allE:
   i,j=min(allE);orb={(g[32+i],g[j])for g in G0};assert orb<=allE;allE-=orb
   for i,j in orb:dcol[j]+=w[idx]
   idx+=1
  assert idx==len(sizes)and sum(dcol)==demand
  def im(a,g,side,n):return sum(1<<(g[32+i]if side else g[i])for i in range(n)if a>>i&1)
  DY={}
  for ii,(r,c,J)in enumerate(T):
   for jj,(mult,j,*rest)in enumerate(J):
    cap=sum(v for i,v in evidence[ii][jj])
    for g in G0:
     k=(im(r,g,1,30),im(c,g,0,32));h=g[j];vv=DY.setdefault(k,{})
     assert h not in vv or vv[h]==cap;vv[h]=cap
  YY=[]
  for (r,c),d in sorted(DY.items()):
   assert (sum(1<<j for j in d)==c and sum(d.values())<=maximum);YY.append((r,c,[[j,min(v,dcol[j])]for j,v in sorted(d.items())if min(v,dcol[j])>0]))
  (here/f'polar_value_table_{name}.json').write_text(json.dumps({'demand':dcol,'original_max':maximum,'rectangles':YY},separators=(',',':'))+'\n')
 print('PASS global cone-face value capacity',D,'total integer demand',demand,'maximum single-label charge',maximum,'exact lower',bound,'over 11?',bound>11,'field ray/dual inequalities',nr,'dual column orbit blocks',duals,'label-face orbit constraints',len(T),flush=True)
if __name__=='__main__':main([int(x)for x in sys.argv[1:]if x not in ('replay','table')],'replay'in sys.argv,'table'in sys.argv)
