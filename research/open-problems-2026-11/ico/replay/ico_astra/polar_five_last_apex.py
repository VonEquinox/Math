"""The last marked profile of the intrinsic-rank-one, five-failure, six-dimensional polar branch. Analytic square equalities fix four whole plane-label heights, then the two apex-only labels must jointly span its true residual. All precise cone/cover exclusions are necessary only. The other five labels stay unrestricted in Γ_D."""
from polar_rankone_five_bands import *
from gale_full_vertex_space import ref
from scipy.sparse import csr_matrix,csc_matrix
from pathlib import Path
def process():
 pr=catalog()[23];_,_,M,V=pre([]);F=[tuple(r for r,R in enumerate(M)if all(not (R>>i&1) or S[i][j]!=O for j in D if t>>j&1 for i in range(30)))for t in pr];X=[(t,r)for t,f in zip(pr,F)if t!=1<<ap for r in f];T=[t for t in pr if t!=1<<ap]
 H=[[V[r][i]if t>>j&1 else O for t,r in X]+[S[i][j]]for j in base for i in range(30)];P,R=ref(H);assert P==list(range(len(X)))and len(X)==12;co=[l[-1]for l in R[:12]];assert all(sign(x)>0 for x in co);U={t:[sumq(mul(v,V[r][i])for (s,r),v in zip(X,co)if s==t)for i in range(30)]for t in T};assert all(sumq(U[t][i]for t in T if t>>j&1)==S[i][j]for j in base for i in range(30));u=next(t for t in T if t>>ap&1);R0=F[pr.index(1<<ap)];assert len(R0)==11
 # All positive basic conic representations over twelve columns are available in at least one six-dimensional basis. We find candidates over floating point for choosing bases ONLY; lack of floating candidates is not a proof. Certify excluded bases by a sign-stable dense modular/field exact solve below.
 H=[[V[r][i]for r in R0]+[U[u][i]]for i in range(30)];p,rd=ref(list(zip(*H)));assert len(p)==6;HH=[H[i]for i in p];bb=[S[i][ap]for i in p];supports=set()
 for bas in combinations(range(12),6):
  piv,r=ref([[rr[a]for a in bas]+[b]for rr,b in zip(HH,bb)])
  if piv!=list(range(6)):continue
  c=[R[-1]for R in r[:6]]
  if not all(sign(x)>=0 for x in c):continue
  assert all(sumq(mul(rr[a],x)for a,x in zip(bas,c))==S[i][ap] for i,rr in enumerate(H));supports.add(sum(1<<a for a,x in zip(bas,c)if x!=O))
 print('PASS four individually identified shapes; coefficients',[(t,r,int(a[0]),int(a[1]))for(t,r),a in zip(X,co)],'apex rank',len(p),'true positive basic supports',len(supports),flush=True)
 Y0=dd([],'/tmp/ico_polar_dd')[0];YD=dd(D,'/tmp/ico_polar_dd')[0];Y=[(r,c)for r,c in Y0 if c>>ap&1];ms=[sum(1<<a for a,i in enumerate(R0)if not(M[i]&~r))for r,c in Y];lower={}
 for j in range(32):
  if j in D:continue
  cap={t:min((div(S[i][j],U[t][i])for i in range(30)if U[t][i]!=O),key=keyq)for t in T}
  for i in range(30):
   a=sub(S[i][j],sumq(mul(U[t][i],cap[t])for t in T));
   if sign(a)>0:lower[i,j]=a
 E=sorted(lower);m=len(E);full=(1<<m)-1;tr=lambda r,c:sum(1<<k for k,(i,j) in enumerate(E)if r>>i&c>>j&1);yf=[tr(r,c)for r,c in Y];zid={};valid=0
 for i in range(len(Y)):
  for j in range(i,len(Y)):
   union=ms[i]|ms[j]|(1<<11)
   if not any(not(a&~union)for a in supports):continue
   valid+=1;d=yf[i]|yf[j];zid.setdefault(d,(i,j))
 cand=sorted(zid,key=int.bit_count,reverse=True);worst=[]
 for a in cand:
  if not any(not(a&~b)for b in worst):worst.append(a)
 print('two apex-compatible cone faces',len(Y),'unordered feasible or underdetermined',valid,'distinct charged traces',len(cand),'maximal traces',len(worst),'original constrained cells',m,flush=True)
 R=sorted(set(tr(r,c)for r,c in YD)-{0});ls=[];cols=[]
 for k,a in enumerate(R):
  while a:
   e=a&-a;ls.append(k);cols.append(e.bit_length()-1);a-=e
 A=csr_matrix((np.ones(len(ls),dtype=np.int8),(ls,cols)),shape=(len(R),m));un=set(range(len(worst)));proofs=[];weak=[]
 idx=lambda a: [b for b in range(m)if a>>b&1]
 while un:
  k=min(un);e=idx(full^worst[k]);lo=np.zeros(m);lo[e]=-1
  lp=linprog(lo,A_ub=A,b_ub=np.ones(A.shape[0]),bounds=[(0,0)if j not in set(e)else(0,None)for j in range(m)],method='highs');assert lp.success
  w=np.rint(lp.x*10**7).astype(np.int64);mx=int(np.max(A@w));assert mx>0;changed=[]
  for l in un:
   ids=idx(full^worst[l]);d=int(w[ids].sum())
   if d>5*mx:changed.append(l)
  if k not in changed:
   weak.append((k,int(w.sum()),mx));un.remove(k)
  un.difference_update(changed);proofs.append(([int(v)for v in w],mx,changed));print('LP',len(proofs),'branch',k,'exact demand,cap',int(w.sum()),mx,'simultaneously excluded',len(changed),'weak',len(weak),'to check',len(un),flush=True)
 out={'D':D,'cells':E,'R':len(R),'pairs':valid,'zid':[(str(a),zid[a])for a in worst],'proofs':proofs,'weak':weak};Path('polar_five_last_apex.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('FINAL all',len(worst),'unexcluded worst pairs',len(weak),flush=True)
if __name__=='__main__':process()
