"""Find deadline-free or bounded exact integer/refined-cover verdicts for lower-value LP tiers. The parsed original slack determinants and weights are exact for every discarded pair."""
from gamma_dd_census import *
from positive_orbits import G
from refined_cnf import mul,sub,sign,O
from io import StringIO
from functools import lru_cache
@lru_cache(None)
def pairs():
 return [[b for b,(f,h)in enumerate(E[:a])if i!=f and j!=h and SS[i][h]!=O and SS[f][j]!=O and sign(sub(mul(SS[i][j],SS[f][h]),mul(SS[i][h],SS[f][j])))>0]for a,(i,j)in enumerate(E)]
def go(k,D,cap,rank=False):
 key='_'.join(map(str,D));xx=json.loads((here/f'gamma{k}_dd_certificates'/(key+'.json')).read_text());Y,N,m=catalog(D,'/tmp/ico_gam_dd_rank'if rank else '/tmp/ico_gam_dd');w0=[(i,F(q))for i,q in xx['w']];assert audit(Y,w0)==F(xx['q']);G0=[g for g in G if {g[32+j]for j in D}==set(D)];I={p:i for i,p in enumerate(E)};W=[F(0)]*len(E)
 for i,w in w0:
  for g in G0:t,j=E[i];W[I[g[t],g[32+j]]]+=w/len(G0)
 q=lcm(*(w.denominator for w in W))
 if q>10**10:q=10**8 # exact downward truncation to a common small integer denominator; any reduction in demand is rechecked.
 W=[(x*q).numerator//(x*q).denominator for x in W];V=[];maxv=0
 for r,c in Y:
  z=[i for i,(f,j)in enumerate(E)if r>>f&c>>j&1];V.append(z);maxv=max(maxv,sum(W[i]for i in z))
 den=max(q,maxv);h=sum(W);assert 10*den<h<=11*den;f=StringIO();print(len(E),len(Y),den,file=f)
 for w,J in zip(W,pairs()):print(w,len(J),*J,file=f)
 for R in V:print(len(R),*R,file=f)
 cmd=['/tmp/ico_gquota',str(cap)];res=subprocess.run(cmd,input=f.getvalue(),text=True,capture_output=True,check=True);print(key,'q',F(h,den),res.stdout.strip(),flush=True);return res.stdout.split()[0]
def run():
 k=int(sys.argv[1]);t=int(sys.argv[2]);D=[int(j)for j in sys.argv[3:]if j!='rank'];rank='rank'in sys.argv
 if D:go(k,D,t,rank);return
 path=here/f'gamma{k}_dd_certificates';stat=Counter()
 for f in sorted(path.glob('*.json')):
  try:X=json.loads(f.read_text())
  except:continue
  if F(X['q'])<=11:stat[go(k,list(map(int,f.stem.split('_'))),t,rank)]+=1
 print(dict(stat),flush=True)
if __name__=='__main__':run()
