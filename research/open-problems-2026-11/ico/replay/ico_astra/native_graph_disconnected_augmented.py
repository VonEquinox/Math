"""Restricted NMF on a true disconnected flow cut: every native factor shape
is a nonnegative combination of primitive rays with some (not prescribed)
coefficients. Its right factor is shared with the actual original slack. The
extreme supports of the physical per-column fibers force zeros AND positive
primitive coefficients independently of the chosen factorizations."""
from original_eleven_cone_game import A,B,E,h
from pathlib import Path
from collections import Counter
from fractions import Fraction
from functools import reduce
from operator import or_,and_
import sys,json,subprocess
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,bmat
t=h/'nativeGraph';m=int(sys.argv[1]);eq=[a for j,a in enumerate(A)if not m>>j&1];N,_,_,*rr=map(int,subprocess.run(['/tmp/ico9sixpure/elevenCoords'],input=str(len(eq))+' '+' '.join(str(x)for r in eq for x in r)+'\n',text=True,capture_output=True,check=True).stdout.split());O=[rr[i*33]for i in range(N)];L=[list(map(int,l.split()))for l in(t/f'disconnectedFiber{m}.fib').open()];assert len(L)==30 and all(l[0]==j and l[1]+3==len(l)and l[2]==reduce(and_,l[3:])for j,l in enumerate(L));lo=[l[2]for l in L];hi=[reduce(or_,l[3:])for l in L];um=[sum(1<<i for i in range(30)if hi[i]>>u&1)for u in range(N)];I={(1<<30)-1};masks=(1<<30)-1
for q in um:I.update({v&q for v in I})
Y=set()
for j in I:
 if j.bit_count()<2:continue
 a=sum(1<<k for k,v in enumerate(um)if not j&~v)
 if not a:continue
 b=reduce(or_,(O[i]for i in range(N)if a>>i&1))
 if b.bit_count()<2:continue
 Y.add((a,b,j))
Y=sorted(Y);W=[(1,i,j)for i,j in E]+[(1,32+i,j)for j,p in enumerate(lo)for i in range(N)if p>>i&1]+[(2,90,j)for j in range(30)]+[(2,91,i)for i in range(32)];print('cut',m,'primitive rays',N,'original forced cells',len(E),'ray forced cells',sum(v.bit_count()for v in lo),'real augmented rectangle upper',len(Y),'demand constraints',len(W),flush=True)
u,v,g=np.array(Y,dtype=np.int64).T;cols=[]
for w,i,j in W:cols.append((g>>j&1)if i==90 else(v>>j&1)if i==91 else ((v>>i if i<32 else u>>(i-32))&(g>>j)&1))
fs=list(map(frozenset,json.load((h.parent/'ico_mining/ico_exact.json').open())['facets']));G=[]
for line in (h/'eleven_native/H3target.dat').open():
 g=list(map(int,line.split()));
 if sum(1<<g[i]for i in range(30)if m>>i&1)!=m:continue
 op=[fs.index(frozenset(g[j]for j in a))for a in fs];rp=[O.index(sum(1<<op[i]for i in range(32)if o>>i&1))for o in O];G.append((g,op,rp))
W0=set(W);orbit={};u=v=g=None
for k,(w,i,j)in enumerate(W):
 a={(w,90,gg[j])if i==90 else(w,91,op[j])if i==91 else(w,op[i]if i<32 else 32+rp[i-32],gg[j])for gg,op,rp in G}
 assert a<=W0;orbit.setdefault(min(a),[]).append(k)
R=[];Dem=[]
for a,ids in orbit.items():
 R.append(sum((cols[k].astype(np.int16)for k in ids),np.zeros(len(Y),dtype=np.int16)));Dem.append(sum(W[k][0]for k in ids))
del cols
C=np.unique(np.array(R,dtype=np.int16).T,axis=0);D=np.array(Dem);print('target-invariant *bounding dual* only, no actual source symmetry',len(G),len(orbit),len(C),flush=True)
res=linprog(-D,A_ub=C,b_ub=np.ones(len(C)),bounds=(0,None),method='highs-ds',options={'threads':1});assert res.success;ww=np.rint(res.x*10**7).astype(np.int64);tot=int(D@ww);cap=int((C@ww).max());print('native + arbitrary Gamma coefficients together: exact lower',Fraction(tot,cap),tot/cap,'strict',tot>11*cap,flush=True);out={'w':[(int(a),*k)for a,k in zip(ww,orbit)if a],'total':tot,'cap':cap,'Y':len(Y),'forced':sum(v.bit_count() for v in lo)};(t/f'disconnectedAugmented{m}.json').write_text(json.dumps(out,separators=(',',':')))
