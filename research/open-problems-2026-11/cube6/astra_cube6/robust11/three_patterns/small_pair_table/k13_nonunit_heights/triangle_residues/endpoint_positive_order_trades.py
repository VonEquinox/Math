"""After genuine chart congruences, a whole-order move keeps native equality EXACT at every iteration while trading nonnegative basic planes for nonnegative rare planes. A negative intermediate basis coordinate never yields a reported construction."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'mixed_radix_endpoint.py').read_text().split('rng=np.random.default_rng(17495)')[0])
W=C*ordj//60;assert np.all(60*W==C*ordj);Z=np.column_stack([W,-W]);sp=np.array([min(6,v.bit_count())for v in range(64)],dtype='int64')
rng=np.random.default_rng(1753145);best={};hit=set();target=[4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34,36,38,40,42,44,46,48,50,52,54,56,58,60,62,64,66,68,70,72,74,76,78]
for tr in range(int(sys.argv[1])if len(sys.argv)>1 else 3000):
 if not target:break
 d=target[tr%len(target)] if tr<2*len(target) else int(rng.choice(target));m=d//2;idx=int(rng.integers(6));n,x=solve(m,idx,rng);steps=0;last=-1;flat=0;mx=len(rows);pw=rng.uniform(.75,1.25,len(I))
 for cs in range(70):
  bad=np.maximum(-x,0);val=int(bad.sum())
  if val<best.get(d,10**8):best[d]=val;print('nearest upper target scale',d,'remaining illegal basic copies',val,'steps',cs,flush=True)
  if val==0:
   certify(d,x,n);print('PASS actual true scale after integral order trades',d,'outside-chart',int(n.sum()),'source round',tr,'moves',cs,flush=True);hit.add(d);target.remove(d);break
  dv=np.maximum(Z-x[:,None],0);score=(dv*dv+dv).T@pw;score[mx:][n<ordj]=1e12
  # Don't cycle; ties random, allow bounded plateau (every accepted candidate affine profile is exact).
  if last>=0:score[(last+mx)%(2*mx)]=1e12
  now=float((bad*bad+bad)@pw);v=score.min();opt=np.flatnonzero(score<=v+1e-7);j=int(rng.choice(opt))
  if v>now+1e-7:
   if cs<10 or flat>4:break
   opt=np.flatnonzero(score<=now+5);j=int(rng.choice(opt))if len(opt)else j
  if abs(v-now)<1e-7:flat+=1
  else:flat=0
  if flat>6:break
  x=x-Z[:,j];n[j%mx]+=ordj[j%mx]*(1 if j<mx else -1);last=j
