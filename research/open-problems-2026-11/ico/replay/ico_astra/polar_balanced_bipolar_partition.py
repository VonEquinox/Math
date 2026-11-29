from polar_balanced_bipolar_cnf import *
from positive_orbits import G
from scipy.optimize import linprog
import numpy as np,subprocess,tempfile,gzip,os
def main(p=5,ph=3,b=13):
 f=h/f'polar_balanced_4d_slopes_p{p}r{ph}.json';X=json.loads(f.read_text());C=X['masks'];ix={c:i for i,c in enumerate(C)};assert len(ix)==len(C)
 def act(c,g):return sum(1<<g[i]for i in range(32)if c>>i&1)
 gp=[[ix[act(c,g)]for c in C]for g in G]
 def orbit(a):return {tuple(sorted(v[k]for k in a))for v in gp}
 phy={tuple(t)for t in X['allowed']};reps=[]
 while phy:
  t=min(phy);o=orbit(t);reps.append((t,len(phy&o)));phy-=o
 reps.sort(key=lambda a:(-len(a[0]),a[0]));FF=[]
 for t,sz in reps:
  ts=set(t)
  if not any(any(ts<=u for u in orbit0)for rep,orbit0 in FF):FF.append((t,[set(u)for u in orbit(t)]))
 print('P projective F',p,'direction count',len(X['slopes']),'maximal H3-equivalent spectral subcatalogs',len(FF),'before inclusion',len(reps),flush=True)
 done=Counter();hout=[]
 with tempfile.TemporaryDirectory(prefix='polar4bipolar')as tmp:
  tt=Path(tmp);exe=h.parent/'ico_mining/external/Cadical/build/cadical';dest=h/f'polar_bipolar_r{p}_{ph}_b{b}';dest.mkdir(exist_ok=True)
  for k,(t,orb)in enumerate(FF):
   F=[C[i]for i in t];A=np.array([[int(c>>j&1)for j in range(32)]for c in F]+[[2*int(k==j)for j in range(32)]for k in range(32)],dtype=np.int64);lp=linprog(-2*np.ones(32),A_ub=A,b_ub=np.ones(len(A)),bounds=(0,None),method='highs');assert lp.success;w=np.rint(lp.x*10**7).astype(np.int64);cap=int(np.max(A@w));tot=2*int(w.sum());res='LP'
   if tot<=b*cap:
    cn=tt/'b.cnf';pr=tt/'p';gen(cn,b,allowed=set(F));v=subprocess.run([exe,'-q','--no-binary','-t','45',cn,pr],capture_output=True)
    if v.returncode==20:
     q=subprocess.run(['/tmp/ico_drattrim',cn,pr],capture_output=True,text=True);assert 's VERIFIED'in q.stdout;(dest/(str(k)+'.gz')).write_bytes(gzip.compress(pr.read_bytes(),5));res='DRAT'
    else:
     res='ADMISSIBLE' if v.returncode==10 else 'OPEN';(dest/(str(k)+'.model')).write_bytes(v.stdout)
   done[res]+=1;hout.append({'id':k,'catalog':F,'weights':w.tolist(),'demand':tot,'max':cap,'status':res});print('case',k,'of',len(FF),'faces',len(t),'dual',round(tot/cap,4),'status',res,flush=True)
  (dest/'catalog.json').write_text(json.dumps(hout,separators=(',',':'))+'\n')
 print('FINAL polarized class census, geometric signs still free,',dict(done),flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
