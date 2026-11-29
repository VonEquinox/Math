from six_lp_first import *
import json,collections,itertools
from scipy.sparse import vstack,hstack,eye,csr_matrix
jt=json.load(open(P/f'sig6-{k}.json'));T=[tuple(x) for x in jt['types']];opt={int(e):os for e,os in jt['options'].items()}
V=[s for s in range(1,128) if s.bit_count()<=3];rk=np.array([m.bit_count() for m in V])
pr=np.stack([rawA[:,rk==i].sum(1) for i in (1,2,3)],axis=1)
tmap={v:j for j,v in enumerate(T)};ct=np.array([tmap.get(tuple(row),-1) for row in pr])
def check(ids,ds,counts):
 use=np.nonzero(counts)[0].tolist();jj=[np.flatnonzero(ct[ids]==g) for g in use];sets=[ids[J] for J in jj];n=[int(counts[g]) for g in use]
 if any(len(s)==0 for s in sets):return [],[]
 # Each catalogue count for this particular profile vector is exact. Add corresponding forced point equalities from layer quota.
 targ=np.array([int(q) for q in ds]);# ds may have truncated previously-covered vertices; any layer additional inequalities used below are optional.
 roots=[];history=[]
 for it in range(5):
  # A group can meet at most r_g copies of a vertex. If tight, remove all planes missing that vertex from all groups that could contribute.
  for t in range(4):
   ar=[rawA[q] for q in sets];mx=[m.max(axis=0) for m in ar];ub=np.array(n)@np.array(mx)
   if (ub<targ).any():return [],[]
   eq=(ub==targ)&(targ>0);S=[ss[(a[:,eq]>=m[eq]).all(axis=1)] if eq.any() else ss for ss,a,m in zip(sets,ar,mx)]
   if any(not len(s) for s in S):return [],[]
   same=all(len(y)==len(z) for y,z in zip(S,sets));sets=S
   if same:break
  kept=np.concatenate(sets);ii=np.concatenate([np.repeat(i,len(st)) for i,st in enumerate(sets)]);ncol=len(kept);A=rawA[kept]
  # Discover a fractional dual y≥0 for weighted group capacities.
  # One extra variable per group, v_g>= max of each group's columns.
  obj=np.r_[-targ,n];X=csc_matrix(np.column_stack((A,-np.eye(len(sets),dtype=np.int8)[ii])))
  res=linprog(obj,A_ub=X,b_ub=np.zeros(ncol),bounds=[(0,1)]*63+[(0,None)]*len(sets),method='highs')
  if res.x is None:break
  y=np.maximum(np.rint(res.x[:63]*100000).astype(np.int64),0);assert y.max(initial=0)<=100001
  w=rawA[kept]@y;wm=np.maximum.reduceat(w,np.cumsum([0]+[len(x) for x in sets[:-1]]));cap=int(np.array(n)@wm);need=int(targ@y);gap=cap-need
  if gap<0:return [],[]
  off=0;new=[]
  for sg,lim in zip(sets,wm):
   new.append(sg[w[off:off+len(sg)]>=lim-gap]);off+=len(sg)
  history.append([ncol,int(sum(map(len,new))),gap])
  if all(len(s)==len(z) for s,z in zip(sets,new)):break
  sets=new
 return use,sets
if __name__=='__main__':
 mode=int(sys.argv[2]);root=P/f'six{k}-sig{mode}';root.mkdir(exist_ok=True)
 done=set()
 for log in sys.argv[3:]:
  for line in open(log):
   if ' cert 1 ' in line:done.add(int(line.split()[0]))
 order=sorted(range(len(G)),key=lambda i:len(np.load(P/f'six{k}-col{mode}/g{i}.npy')),reverse=False)
 for i in order:
  if i in done:continue
  out=root/f'g{i}.txt'
  if out.exists():continue
  g,h,_,_,ds=G[i];E=M-h;ids=np.load(P/f'six{k}-col{mode}/g{i}.npy');sent=left=0;tc=time.monotonic();body=[]
  if len(ids):
   for j,c in enumerate(opt[E]):
    u,ss=check(ids,ds,np.array(c));sent+=1
    if not u:continue
    nums=[i,j,len(u)];nums2=[]
    for typ,q in zip(u,ss):nums.extend([typ,c[typ],len(q)]);nums2.extend(map(int,q))
    body.append(' '.join(map(str,nums))+' '+' '.join(map(str,nums2))+'\n');left+=1
  out.write_text(''.join(body));print(i,'profiles',sent,'remaining',left,'sec',round(time.monotonic()-tc,3),flush=True)
