"""Independent proof: twenty positively weighted target cells; any problematic pair of apex supports is discarded by a directly verified exact field-valued Farkas separating functional, rather than the first proof's full primal basic-solution enumeration."""
from polar_rankone_five_bands import *
from gale_full_vertex_space import ref
from scipy.optimize import linprog
from itertools import combinations,combinations_with_replacement
def main():
 X=json.loads((h/'polar_five_last_apex.json').read_text());w=X['proofs'][0][0];WE={tuple(e):int(v)for e,v in zip(X['cells'],w)if v};assert len(WE)==20;assert X['D']==list(D)
 _,_,M,V=pre([]);P=tuple(sorted([5,68,80,256,256,273]));Y=[(r,c)for r,c in dd([],'/tmp/ico_polar_dd')[0]if c>>8&1];assert len(Y)==78
 # Directly substituted field coefficients from the discovered unique square solution, verified against ALL square observations and exact full column rank.
 vals={5:[(1,(4,0)),(30,(0,4)),(50,(0,4)),(53,(4,0))],68:[(2,(0,4)),(3,(0,4))],80:[(0,(4,0)),(7,(0,4)),(8,(0,4)),(16,(4,0))],273:[(19,(0,4)),(60,(0,4))]}
 for t in vals:
  mask=sum(1<<i for i in range(30)if any(t>>j&1 and S[i][j]==O for j in D));assert [r for r,v in vals[t]]==[n for n,R in enumerate(M)if not(mask&R)]
 X=[(t,r)for t in vals for r,v in vals[t]];U={t:[sumq(mul(a,V[r][i])for r,a in v)for i in range(30)]for t,v in vals.items()};H=[[V[r][i]if t>>j&1 else O for t,r in X]for j in base for i in range(30)];assert len(ref(H)[0])==12
 assert all(sumq(U[t][i]for t in vals if t>>j&1)==S[i][j]for j in base for i in range(30))
 for i,j in WE:
  hgt=sumq(mul(U[t][i],min((div(S[k][j],U[t][k])for k in range(30)if U[t][k]!=O),key=keyq))for t in U);assert sign(sub(S[i][j],hgt))>0
 YD=dd(D,'/tmp/ico_polar_dd')[0];charges=[sum(v for(i,j),v in WE.items()if r>>i&c>>j&1)for r,c in YD];mx=max(charges);assert mx==10000000
 # Find an exact separator for each low-demand pair, normalized by b.y=-1. Discovery via LP; use only the rebuilt Q(phi) inequalities in the proof. Zero-coordinates can be imposed freely as an exact basis fixing gauge.
 rr=[n for n,R in enumerate(M)if all(not (R>>i&1)or S[i][ap]!=O for i in range(30))];assert len(rr)==11
 B=[V[r]for r in rr]+[U[273]];p=ref(B)[0];assert len(p)==6;B=[[v[i]for i in p]for v in B];b=[S[i][ap]for i in p];one=(1,0);N=( -1,0);E=[[one if i==j else O for j in range(6)]for i in range(6)];passed={};flo=lambda a:[fl(x)for x in a]
 def separate(mask):
  if mask in passed:return
  A=[v for i,v in enumerate(B)if mask>>i&1];af=np.asarray(list(map(flo,A)));bf=np.asarray(flo(b));rank=6
  lp=linprog(np.r_[np.ones(6),np.ones(6)],A_ub=np.hstack((-af,af)),b_ub=np.zeros(len(A)),A_eq=np.r_[bf,-bf].reshape(1,12),b_eq=[-1],bounds=(0,None),method='highs');assert lp.success
  y=lp.x[:6]-lp.x[6:];act=[v for v in A+E if abs(np.dot(flo(v),y))<1.e-7]
  for rows in combinations(act,5):
   piv,red=ref([b+[N]]+[list(v)+[O]for v in rows])
   if piv!=list(range(6)):continue
   y=[l[-1]for l in red[:6]];dot=lambda r:sumq(mul(a,c)for a,c in zip(r,y));assert dot(b)==N
   if all(sign(dot(v))>=0 for v in A):passed[mask]=y;return
  raise AssertionError('no strict separator reconstructed')
 stats=[0,0];mind=None;needed=[]
 for (r,c),(s,d)in combinations_with_replacement(Y,2):
  demand=sum(v for(i,j),v in WE.items()if not((r>>i&c>>j&1)or(s>>i&d>>j&1)))
  if demand>5*mx:stats[0]+=1;mind=demand if mind is None else min(mind,demand);continue
  mask=sum(1<<a for a,x in enumerate(rr)if not(M[x]&~r)or not(M[x]&~s))|(1<<11);needed.append(mask);separate(mask);stats[1]+=1
 assert sum(stats)==3081;print('PASS independent 20-cell certificate: all 3081 unordered possible pairs of apex-containing Γ0 faces (repetition allowed):',stats[0],'direct original-capacity contradictions, minimum strict charged requirement',mind,'against 5 x',mx,';',stats[1],'remaining pairs impossible by',len(passed),'distinct exact Q(phi) Farkas separators. No primal-basis census used.',flush=True)
if __name__=='__main__':main()
