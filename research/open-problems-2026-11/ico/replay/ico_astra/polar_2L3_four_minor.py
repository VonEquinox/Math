"""Complete colored true signed-line shapes, no positive-rectangular inflation: exactly three marked opposite pairs in two or three transverse classes, <=2 true L slots, exactly four failed pentavalent targets. Rebuild the one-pair three-singleton trees and four independent direct-slot cases, then check simultaneous missed rank-ten minors across every true sheet (including one raw sheet shared between two virtuals in the DS case). A 'passed' case is not a realization."""
from polar_r2_3line_tree_physical import *
from polar_r2_three_line_four_minor_sieve import minimal,twin,pair
from polar_r2_twoline_three_pairs import groups
from polar_rankone_four_line_cones import calc
import inspect,os
import polar_rankone_four_line_cones as cc
import polar_rankone_four_line as geo
# The affine-tree root parametrisation has no use for the original bound <=2 on the NUMBER of independent zero singletons. Extend only that assertion for the new one-pair + three-direct case.
ns=dict(vars(geo));exec(inspect.getsource(geo.shape).replace('len(si)<=2','len(si)<=3'),ns);cc.shape=ns['shape']
@lru_cache(None)
def canonical(K,p0):
 g0=[g for g in G if {g[j]for j in K}==set(K)];prefix=[]
 for g in g0:
  q=tuple(sum(1<<g[j]for ix,j in enumerate(K)if p0[k]>>ix&1)for k in range(5));pr=tuple(sorted(x for x in q if x));prefix.append((pr,q))
 return min(prefix)
@lru_cache(None)
def cards(K):
 tag='_'.join(map(str,K));P=old(K);w={P[x['p']]:x for x in json.loads((h/f'polar_four_tree_{tag}.json').read_text())['profiles']};w.update({tuple(pr):v for pr,v in json.loads((h/f'polar_r2_3line_extra_{tag}.json').read_text())});return w
@lru_cache(None)
def faces0(K,pr):
 x=cards(K).get(pr)
 if x is not None:return x.get('face_tuples',[])
 if len(pr)==4:
  assert all(x.bit_count()==1 for x in pr)and len(set(pr))==4;return [('direct',[(sum(1<<i for i in range(30)if S[i][t.bit_length()-1]!=O),t)for t in pr])]
 assert len(pr)==5
 x=calc(K,-1,pr,basis0());return x.get('face_tuples',[])if x is not None else []
@lru_cache(None)
def oneS(D,r,t,ik):
 if dim(D,r)==dim((),r):return ()
 return twin(D,r,t,ik)
@lru_cache(None)
def disj(a,b):return tuple(minimal([x|y for x in a for y in b if not(x&y)]))
def check(K,p,mode):
 ik=sum(1<<j for j in K);pr,q=canonical(K,p);F=faces0(K,pr);out=[];stats=Counter();mp={};
 for i,u in enumerate(pr):mp.setdefault(u,[]).append(i)
 mp={u:ids[:]for u,ids in mp.items()};li=[mp[t].pop(0)if t else None for t in q];assert sorted(i for i in li if i is not None)==list(range(len(pr)))
 for ix,(v,fs)in enumerate(F):
  dead=0;bad=False
  for i in (0,1):
   if li[i]is None:continue
   r,c=fs[li[i]];u=miss(r,c)
   if u&dead:bad=True;break
   dead|=u
  if bad:stats['2real']+=1;continue
  H0=[]
  for group in groups(mode):
   if len(group)==1:
    l=group[0];t=q[l];r,c=fs[li[l]];D=tuple(j for j in K if not(t>>j&1));Y=oneS(D,r,t,ik);combine=pair(Y,dead)
   else:
    a,b=group;t=q[a]|q[b];r1=fs[li[a]][0];r2=fs[li[b]][0];D=tuple(j for j in K if not(t>>j&1));l0=sorted((tuple(x for x in oneS(D,r,mark,ik)if not(x&dead))for r,mark in[(r1&r2,t),(r1,q[a]),(r2,q[b])]),key=len);combine=disj(disj(l0[0],l0[1]),l0[2])
   H0.append(combine)
   if not combine:break
  if any(not x for x in H0):stats['raw_nonbalance_or_intragroup_minor']+=1;continue
  U=(0,)
  for x in sorted(H0,key=len):U=disj(U,x)
  if U:stats['keep']+=1;out.append(ix)
  else:stats['multiple_group_misses']+=1
 return stats,out,len(F)
def runx(mode,idx,mod):
 A=json.loads((h/f'polar_r2_2l3_{mode}_4.json').read_text());tot=Counter();fc=0
 for m,(K,sz,n,z,opts)in enumerate(A):
  if m%mod!=idx:continue
  K=tuple(K);R=[];st=Counter()
  for p,num in opts:
   a,ls,c=check(K,tuple(p),mode);st['no_joint_shapes']+=not c;st.update(a);fc+=c
   if ls:R.append([p,num,ls]);
  tot.update(st);tag='_'.join(map(str,K));(h/f'polar_2L3_fminor_{mode}_{tag}.json').write_text(json.dumps({'K':K,'num':len(opts),'stats':dict(st),'keep':R},separators=(',',':'))+'\n');print('true four target',K,mode,'colored starts',len(opts),'shape/minor counts',dict(st),'remaining colored',len(R),flush=True)
 print('PASS shard',idx,mod,mode,dict(tot),'faces tested',fc,flush=True)
if __name__=='__main__':runx(sys.argv[1],*map(int,sys.argv[2:]))
