"""All actual five-core physical square splits without continuous numerical shape sampling. For each true virtual height in the unique square shape, enumerate exactly its paired fractional partition v=a+b in Gamma_D. Its two sheets have fixed row/column compatibility envelopes on each target-compatibility face. Their respective union (for each of the two independent virtual slots) is relaxed. An integer weight proves any chosen combination needs more than four *other* Gamma_K labels. No LP dual floating value is trusted."""
from polar_r2_three_line_five_coarse import *
from polar_r2_three_line_four import catalog
from collections import defaultdict
def solve(K,idx):
 K=tuple(K);A=K[-1]if len(K)==5 else 0;Q=square();
 if len(K)==5:P=next(x[3]for x in json.loads((h/'polar_r2_3line_cores5.json').read_text())if tuple(x[0])==K)[idx][0]
 else:
  assert K==(0,2,4,6);act=next(x[3]for x in json.loads((h/'polar_r2_3line_cores4.json').read_text())if tuple(x[0])==K);P=[v for v,n0 in act if 0 in v][idx];assert len([v for v,n0 in act if 0 in v])==2
 qout=9-sum(bool(p)for p in P);E,Hc=catalog(K);n=len(E);full=(1<<n)-1
 @lru_cache(None)
 def re(r,c):return sum(1<<e for e,(i,j)in enumerate(E)if r>>i&c>>j&1)
 omit=0;V=[];fixed=[]
 for l,m in enumerate(P):
  if not m:continue
  if m&15:v=Q[m&15]
  else:
   adj=[z for z in P if z&16 and z&15]
   if not adj:v=tuple(row[A]for row in S)
   else:
    b=Q[adj[0]&15];assert all(z==O or S[i][A]!=O for i,z in enumerate(b));s=max((div(z,S[i][A])for i,z in enumerate(b)if S[i][A]!=O),key=keyq);v=tuple(sub(mul(s,row[A]),v)for row,v in zip(S,b))
  if l<3:
   supp=sum(1<<i for i,w in enumerate(v)if w!=O);fixed.append((v,raysupport(supp)));continue
  D=tuple(j for t,j in enumerate(K)if not(m>>t&1));f=SPLIT(v,D);a=[]
  for _,c,z in f:
   y=0
   for j in (0,1):
    r=0
    for w in z[j]:r|=sum(1<<i for i,q in enumerate(w)if q!=O)
    y|=re(r,c[j])
   a.append(y)
  v=maxim(a);V.append(v);print('virtual complete split',K,idx,m,len(f),'unique maximal target envelopes',len(v),flush=True)
 best={(l,j):min((div(S[i][j],x)for i,x in enumerate(v)if x!=O),key=keyq)for l,(v,c)in enumerate(fixed)for j in range(32)if c>>j&1}
 for e,(i,j)in enumerate(E):
  b=sumq(mul(v[i],best[l,j])for l,(v,c)in enumerate(fixed)if c>>j&1)
  if sign(sub(b,S[i][j]))>=0:omit|=1<<e
 sets=sorted({full&~(omit|a|b)for a in V[0]for b in V[1]},key=lambda y:(y.bit_count(),y))
 print('all joint physical envelopes',K,idx,len(sets),'minimum forced by pure support and 3 fixed physical pieces',min(map(int.bit_count,sets)),flush=True)
 rr=[];cc=[]
 for l,hh in enumerate(Hc):
  z=list(bits(hh));rr+=[l]*len(z);cc+=z
 M=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(len(Hc),n));pend=set(range(len(sets)));wls=[];wk=[];fn=h/f'polar_r2_3line_fastsplit_{A}_{idx}.json';old=json.loads(fn.read_text())if '--replay'in sys.argv else []
 def mass(mask,w):
  return sum(t*((mask&a).bit_count())for t,a in w)
 def use(w):
  wby=defaultdict(int)
  for i,g in enumerate(w):
   if g:wby[int(g)]|=1<<i
  cap=int((M@w).max());W=list(wby.items());gone={i for i in pend if mass(sets[i],W)>qout*cap};pend.difference_update(gone);return cap,len(gone)
 if '--replay'in sys.argv:
  assert old['P']==list(P)and old['E']==[list(z)for z in E]
  for ww in old['weights']:
   w=np.zeros(n,dtype=np.int64)
   for i,t in ww:assert type(t)==int and 0<t<=10**8;w[i]=t
   use(w)
  assert not pend;print('PASS exact twin-face masks and multiple-label charge against all',len(Hc),'Gamma_K traces.',flush=True);return
 while pend:
  j=min(pend);ids=list(bits(sets[j]));lp=linprog(-np.ones(len(ids)),A_ub=M[:,ids],b_ub=np.ones(len(Hc)),bounds=(0,None),method='highs');assert lp.success;w=np.zeros(n,dtype=np.int64);w[ids]=np.rint(1.e7*lp.x).astype(np.int64);cap,num=use(w)
  if j in pend:wk.append(j);pend.remove(j)
  if num:wls.append([[a,int(t)]for a,t in enumerate(w)if t])
  print('required',K,idx,j,'numeric demand exact',int(w[ids].sum()),'single cap',cap,'strict elimination',num,'still',len(pend),'weak',len(wk),flush=True)
  if len(wk)>12 and '--all'not in sys.argv:break
 fn.write_text(json.dumps({'P':P,'E':E,'weights':wls,'weak':wk,'unfinished':len(pend)},separators=(',',':'))+'\n')
 print('RESULT',K,idx,'joint real possibilities',len(sets),'unclosed',len(wk)+len(pend),flush=True)
if __name__=='__main__':solve((0,2,4,6,int(sys.argv[1]))if int(sys.argv[1])else(0,2,4,6),int(sys.argv[2]))
