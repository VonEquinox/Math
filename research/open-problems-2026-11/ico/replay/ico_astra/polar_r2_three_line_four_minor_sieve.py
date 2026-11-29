"""Use all 1080 genuinely rank-ten physical deletion-minor certificates simultaneously: in every candidate no minor may omit two of the eleven true labels. In particular each of the two real sheets of each virtual must, on its own ONE compatible cone face, hit all minors already omitted by any other core label. Marked true real and virtual height envelopes may over-cover; no positivity of optional cells is inferred."""
from polar_r2_three_line_four import *
from polar_r2_3line_common_residual import faces
from deleted_ten_half import catalog as minor_catalog
from functools import reduce
from operator import or_
H=sorted((b,a)for a,b in minor_catalog());assert len(H)==1080;N=(1<<len(H))-1
@lru_cache(None)
def miss(r,c):
 return sum(1<<i for i,(R,C)in enumerate(H)if not(R&r)or not(C&c))
def minimal(x):
 z=[]
 for m in sorted(set(x),key=lambda m:(m.bit_count(),m)):
  if all(w&~m for w in z):z.append(m)
 return z
@lru_cache(None)
def twin(D,r,mark,allm):
 rr1=[z for z in rr(D)if not(z&~r)];rs=reduce(or_,rr1,0)
 if not rs:return ()
 F=faces(rr1)+[(rs,raysupport(rs))];Ms=[miss(n,c&(~allm|mark))for n,c in F if not(mark&~c)]
 return tuple(minimal(Ms))
@lru_cache(None)
def pair(a,dead):
 x=[t for t in a if not(t&dead)];return tuple(minimal(b|c for i,b in enumerate(x)for c in x[i:]if not(b&c)))
def solve(K):
 K=tuple(K);C=next(x for x in json.loads((h/'polar_r2_3line_cores4.json').read_text())if tuple(x[0])==K);fam={form(K,p)for p,m in C[3]};oldP=old(K);tags='_'.join(map(str,K));A=(h/f'polar_four_tree_{tags}.json');od={oldP[z['p']]:z for z in json.loads(A.read_text())['profiles']};od.update({tuple(pr):v for pr,v in json.loads((h/f'polar_r2_3line_extra_{tags}.json').read_text())});qK=sum(1<<j for j in K);stat=Counter();keep=[];nfail=0;
 for pr,V in sorted(fam):
  z=od[pr];tot=Counter();sur=[]
  for j,(f0,fs)in enumerate(z.get('face_tuples',[])):
   dead=0;v=[]
   for t,(r,c)in zip(pr,fs):
    if t in V:
     D=tuple(j for j in K if not(t>>j&1))
     if dim(D,r)==dim((),r):tot['balanced']+=1;break
     v.append((D,r,t));continue
    m=miss(r,c)
    if m&dead:tot['real_2_miss']+=1;break
    dead|=m
   else:
    assert len(v)==2
    a,b=[pair(twin(d,r,t,qK),dead)for d,r,t in v]
    if not a or not b:tot['twin_internal']+=1
    elif not any(not(x&y)for x in a for y in b):tot['cross_twins']+=1
    else:sur.append(j);tot['survive']+=1
  if sur:keep.append([pr,V,sur])
  else:nfail+=1
  stat.update(tot)
 print('K',K,'all colored cores',len(fam),'all newly expanded joint-face statuses',dict(stat),'remaining profiles',len(keep),'impossible',nfail,flush=True);(h/f'polar_r2_3line_minor_{tags}.json').write_text(json.dumps({'K':K,'keep':keep,'st':dict(stat)},separators=(',',':'))+'\n')
if __name__=='__main__':
 a,b=map(int,sys.argv[1:3])
 for t,(K,sz)in enumerate(reps(4)):
  if t%b==a:solve(K)
