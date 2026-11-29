"""Cut18 pure/simple restrictions. Input p18-live.in created from certified full profile census. Filter on proved mechanisms only."""
from pathlib import Path
from collections import Counter
import sys
p=Path(__file__).resolve().parent
In=(p/'p18-live.in').read_text().splitlines();N=int(In[0]);points=[s for s in range(1,128)if 1<=s.bit_count()<=3]
cols={}
for i,line in enumerate(In[1:1+N]):
 t,d,*z=map(int,line.split());sc=tuple(z[:7]);c=z[8];h=[sum(bool(c>>j&1) and s.bit_count()==k for j,s in enumerate(points))for k in (1,2,3)];cols[i]=(sc,h,60-sum(a*b for a,b in zip(h,(10,2,1))))
K=int(In[1+N]);rows=In[2+N:];assert len(rows)==K;ct=Counter();gct=Counter();keep=[];sub=[]
for j,line in enumerate(rows):
 g,k,m,*r=map(int,line.split());f=r[:m];u,v,L=r[m:m+3];t=r[m+3:];sel=list(zip(t[::2],t[1::2]));assert len(sel)==L
 n=(u.bit_count()==1)+(v.bit_count()==1);lw=sum(h*cols[t][2]for t,h in sel);spos=n+2*(21-m)-77+sum(h*cols[t][1][0]for t,h in sel)
 assert spos>=0
 if any(cols[t][0]==(0,0,0,0,0,1,1)for t,h in sel):reason='an_extra_cut_forbidden'
 elif not n:reason='no_weak_singleton'
 elif n==1 and (spos>0 or lw):reason='mixed_has_proven_impossible_decoration'
 elif n==2 and (spos>=2 or lw and(spos>=1 or 23-lw<=6)):reason='two_weak_singletons_cheap_impossible_decoration'
 else:reason='keep';keep.append(line);sub.append(f'{g} {k} {u} {v}');gct[g]+=1
 ct[reason]+=1
print('original LP open',K,'filters',dict(ct),'surviving by graph',sorted(gct.items()))
(p/'p18-filtered.in').write_text('\n'.join(In[:1+N]+[str(len(keep))]+keep)+'\n');(p/'p18-filtered.tsv').write_text('\n'.join(sub)+'\n')
