"""Simultaneously choose enclosing rectangles for the four true sheets (two virtual twins), not their separately aggregated over-envelopes. All must hit every literal rank-ten deletion minor that any other label misses. For each surviving joint choice, all remaining four genuine labels must meet these mandatory minors, and lie in the common residual sum space. Supports are always enlarged, never asserted positive. Required cells outside all seven marked rectangles must be covered by those four remaining choices."""
from polar_r2_three_line_four_minor_sieve import *
from polar_r2_3line_common_residual import faces
from functools import reduce
from operator import or_
from hashlib import sha256
def solve(K):
 K=tuple(K);T='_'.join(map(str,K));x=json.loads((h/f'polar_r2_3line_minor_{T}.json').read_text());fes=json.loads((h/f'polar_four_tree_{T}.json').read_text());F=old(K);od={F[z['p']]:z for z in fes['profiles']};od.update({tuple(p):v for p,v in json.loads((h/f'polar_r2_3line_extra_{T}.json').read_text())});C=json.loads((h/f'polar_r2_common_{T}.json').read_text());tags={tuple(v):i for v,i in C['tag']};E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];full=(1<<len(E))-1;allk=sum(1<<j for j in K);out=[]
 @lru_cache(None)
 def re(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 @lru_cache(None)
 def options(D,r,mark):
  ray=[z for z in rr(D)if not(z&~r)];rs=reduce(or_,ray,0);G=faces(ray)+[(rs,raysupport(rs))];u={(re(x,c&(~allk|mark)),miss(x,c&(~allk|mark)))for x,c in G if not(mark&~c)};return u
 def dom(ls):
  out=[]
  for r,m in sorted(set(ls),key=lambda t:(-t[0].bit_count(),t[1].bit_count())):
   if not any(not r&~e and not g&~m for e,g in out):out.append((r,m))
  return out
 def twins(D,r,mark,dead):
  A=dom((u,m)for u,m in options(D,r,mark)if not(m&dead));L=[(u|v,m|n)for i,(u,m)in enumerate(A)for v,n in A[i:]if not(m&n)];return dom(L)
 for pr,V,js in x['keep']:
  if len(pr)==4:continue
  id0=tags[tuple(V)];_,_,global0=C['X'][id0];globalr=[(re(r,c&~allk),miss(r,c&~allk))for r,c in global0];z=od[tuple(pr)]
  for j in js:
   f0,fs=z['face_tuples'][j];cc=dead=0;v=[]
   for t,(r,c)in zip(pr,fs):
    if t in V:D=tuple(j for j in K if not(t>>j&1));v.append((D,r,t));continue
    assert not(dead&miss(r,c));dead|=miss(r,c);cc|=re(r,c)
   a,b=[twins(d,r,t,dead)for d,r,t in v];nvalid=0;stat=Counter();cand=set()
   for u,mm in a:
    for v,nn in b:
     if mm&nn:continue
     nvalid+=1;dead2=dead|mm|nn;need=full&~(cc|u|v);cand.add((dead2,need))
   print('K',K,'profile',pr,'virtuals',V,'face',j,'individual compatible twin pairs',len(a),len(b),'joint choices',nvalid,'distinct absent-minor/required-cell pairs',len(cand),flush=True)
   open0=[];cache={}
   for bset,need in cand:
    if bset not in cache:
     possible=[r for r,b in globalr if not(b&bset)];cache[bset]=(possible,reduce(or_,possible,0))
    L,allL=cache[bset]
    if need&~allL:stat['cell_impossible']+=1;continue
    if not L:stat['zero_face']+=1;continue
    scope={l&need for l in L}-{0}
    # Cheap rigorous lower: if five cells cannot pair in ANY one actual allowed Gamma face, width4 cannot suffice. Greedy search with bounded branching is for positive witnesses only.
    masks={i:0 for i in bits(need)}
    for a0 in scope:
     for i in bits(a0):masks[i]|=a0
    def clique(g,k):
     if not k:return ()
     if g.bit_count()<k:return None
     for r0 in sorted(bits(g),key=lambda i:(g&masks[i]).bit_count()):
      if not(g>>r0&1):continue
      g^=1<<r0;v=clique(g&~masks[r0],k-1)
      if v is not None:return (r0,*v)
      if g.bit_count()<k:break
     return None
    w=clique(need,5)
    if w is not None:stat['five_fooling']+=1;continue
    stat['remain']+=1;open0.append([str(bset),str(need)])
   print('RESULT K',K,'colored',V,'face',j,'complete rank-ten plus outside support',dict(stat),flush=True);out.append([pr,V,j,len(cand),dict(stat),open0])
 (h/f'polar_r2_3line_minor2_{T}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
 a,b=map(int,sys.argv[1:3])
 for t,(K,sz)in enumerate(reps(4)):
  if t%b==a:solve(K)
