"""Search for explicit optima with two singleton losses and a triple loss. Negatives/timeouts are never proof."""
from one3_sym import *
from itertools import combinations
import sys
T=7;Usets=[(1,1,T),(8,8,T),(1,2,T),(1,8,T),(8,16,T)]
def labmarks(g,u):return tuple(sorted(on(s,g)for s in u))
def main(pcut,pure,dates,sec):
 E=[s for s in V if s.bit_count()==2];incV={s:j for j,s in enumerate(V)};allro=allrows(1,pure);lines=[];c=[]
 for (d,a),(S,H,lss)in allro.items():
  if lss>24 or a==(0,0,0,0,0,1,1):continue
  for k,s in enumerate(S):lines.append((d,s.tolist(),lss))
  c.append(H.T)
 Hraw=np.vstack(c).astype(np.int64);loss=np.array([e[2]for e in lines],int);assert len(Hraw)==len(loss)
 for u in Usets:
  mark=tuple(sorted(u));G=[pi for pi in permutations(range(7))if labmarks(pi,mark)==mark];Y=np.full(63,11,dtype=int)
  for m in u:Y[incV[m]]-=1
  arr=set(combinations(E,21-pcut));fs=[]
  while arr:
   f=min(arr);imgs={tuple(sorted(on(e,pi)for e in f))for pi in G};arr-=imgs
   if sum((e&T).bit_count()==1 for e in f)<2:continue
   fs.append(f)
  fs=sorted(fs,key=lambda f:(abs(2-sum((e&T).bit_count()==1 for e in f)),f));found=False
  for fi,f in enumerate(fs[:dates]if dates else fs):
   base=np.array([s.bit_count()*(7-s.bit_count())-sum((e&s).bit_count()==1 for e in f)for s in V],int);need=Y-base;num=27-pcut;up=np.full(63,num);up[[incV[s]for s in u]]=need[[incV[s]for s in u]];inc0=(need==num);zero=(up==0)
   if max(need)>num or min(up)<0:continue
   cols=np.flatnonzero(np.all(Hraw[:,inc0],axis=1)&~np.any(Hraw[:,zero],axis=1));H=Hraw[cols];srows=need>0;X=np.vstack([H[:,srows].T,np.ones(len(cols),int),loss[cols]]);L=np.r_[need[srows],num,0];Hi=np.r_[up[srows],num,24]
   ans=milp(np.zeros(len(cols)),bounds=Bounds(0,num),constraints=LinearConstraint(csc_matrix(X),L,Hi),integrality=np.ones(len(cols)),options={'time_limit':sec});print('graph',pcut,pure,mark,fi+1,'/',len(fs),'cols',len(cols),'status',ans.status,'primal',ans.x is not None,flush=True)
   if ans.x is not None:
    x=np.rint(ans.x).astype(int);assert np.all(X@x>=L)and np.all(X@x<=Hi);D=[(1,[int(bool(e>>i&1))for i in range(7)])for e in E if e not in f]+[(lines[idx][0],lines[idx][1])for n,idx in zip(x,cols)for _ in range(n)];counts=[sum(sum(a[k]for k in range(7)if s>>k&1)==d for d,a in D)for s in V];defi=tuple(sorted(s for s,n in zip(V,counts)for _ in range(max(11-n,0))));assert len(D)==27 and defi==mark;ax=here/f'mixed19-{pcut}-'+Path('x')if False else here/f'mixed19-{pcut}-{"_".join(map(str,mark))}.json';ax.write_text(json.dumps(dict(weak=mark,rows=D)));print('TRUE OPTIMUM',mark,str(ax),flush=True);found=True;break
  print('SWEEP',pcut,pure,mark,found,flush=True)
if __name__=='__main__':main(int(sys.argv[1]),bool(int(sys.argv[2])),int(sys.argv[3]),float(sys.argv[4]))
