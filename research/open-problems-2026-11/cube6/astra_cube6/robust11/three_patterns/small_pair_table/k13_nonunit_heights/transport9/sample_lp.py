"""Sample underlying upper frames; exploratory feasibility until a rational dual certificate is retained."""
import sys,subprocess,numpy as np
from scipy.optimize import linprog
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
D=Path(sys.argv[1]);hdr=list(map(int,(D/'header').read_text().split()));h,nH,e,P,T,nlab,nc=hdr;z=subprocess.Popen(['zstd','-dc',D/'body.zst'],stdout=subprocess.PIPE,text=True);r=z.stdout
S=[m for m in range(1,128)if m.bit_count()<=3];W=np.array([[(m>>i)&1 for i in range(7)]for m in S]);ids={m:i for i,m in enumerate(S)};sg=[ids[i]for i in [1,2,4,8,16,32,64]];pi=[ids[t]for t in S if t.bit_count()==2];tr=[ids[t]for t in S if t.bit_count()==3];q=ids[3]
cols=[tuple(c.count(i)for i in range(7))for c in combinations_with_replacement(range(7),5)];idx={x:i for i,x in enumerate(cols)};TYP=[tuple(sorted((v for v in c if v),reverse=True))for c in cols];sets={t:[j for j in range(462)if TYP[j]==t]for t in set(TYP)}
X=(W@(1-np.array(cols).T)==1).astype(int);U=sets[(1,1,1,1,1)]+sets[(2,1,1,1)]+sets[(3,1,1)];R=Counter();lim=int(sys.argv[2]);step=int(sys.argv[3])if len(sys.argv)>3 else 1
for n in range(nc):
 a=list(map(int,r.readline().split()));H=[idx[tuple(a[i:i+7])]for i in range(0,nH*7,7)];cent=a[nH*7:nH*7+e];bb=a[nH*7+e:nH*7+e+7];last=a[-3:];group=last[1]
 for gg in range(group):next(r)
 if n%step:continue
 Y=U+[i for i in sets[(2,2,1)]if next(v for v,w in enumerate(cols[i])if w==1)in cent];V=X[:,Y];setZ=np.array([[int(TYP[j]==(2,2,1)and cols[j][v]==1)for j in Y]for v in set(cent)],int).reshape(-1,len(Y));Hhit=X[:,H].sum(1);tot=np.ones(63,int)*13;tot[q]=9
 # S surplus supplied as optional argument (job 1111 empty)
 if len(sys.argv)>4:
  for c in sys.argv[4].split(','):
   if c:tot[sg[int(c)]]+=1
 av=np.vstack((np.ones(len(Y),int),V[sg],V[q],V[pi].sum(0),V[tr].sum(0),setZ));rq=np.asarray([32-nH,*list(tot[sg]-Hhit[sg]),9-Hhit[q],260+9+P-Hhit[pi].sum(),455+T-Hhit[tr].sum()]+[cent.count(v)for v in set(cent)])
 a=linprog(np.zeros(len(Y)),A_ub=-V,b_ub=Hhit-tot,A_eq=av,b_eq=rq,bounds=(0,None),method='highs-ds',options={'threads':1});R[a.status]+=1
 if sum(R.values()) in(1,10,50,100,200):print('sample',n,R,flush=True)
 if sum(R.values())>=lim:break
z.terminate();print('FINAL',R,flush=True)
