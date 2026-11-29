"""Certified hierarchical branching on the four actual twins. Given two lists of allowable simultaneous twin-pair row/column envelopes, an entire rectangular decision node may be ruled out using only cells unreachable by every member and minors missed by every member. On compulsory cells the outside posterior distributions have four coordinates. An incompatibility edge is either no common Gamma-compatible true outside label or exact cross ratio less than 1/4; any 5-clique refutes the node by the convex Radon posterior argument (zero compatibility beats even a large numerical cross)."""
from polar_r2_3line_minor_complete import *
from fractions import Fraction
from functools import reduce
from operator import and_,or_
def go(K):
 K=tuple(K);tag='_'.join(map(str,K));raw=json.loads((h/f'polar_r2_3line_minor_{tag}.json').read_text())['keep'];J=json.loads((h/f'polar_four_tree_{tag}.json').read_text());pf=old(K);od={pf[z['p']]:z for z in J['profiles']};od.update({tuple(a):b for a,b in json.loads((h/f'polar_r2_3line_extra_{tag}.json').read_text())});C=json.loads((h/f'polar_r2_common_{tag}.json').read_text());maps={tuple(v):i for v,i in C['tag']};E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];n=len(E);full=(1<<n)-1;allk=sum(1<<j for j in K)
 @lru_cache(None)
 def re(r,c):return sum(1<<b for b,(i,j)in enumerate(E)if r>>i&c>>j&1)
 @lru_cache(None)
 def twinsets(D,r,t,dead):
  rs=[z for z in rr(D)if not(z&~r)];st=reduce(or_,rs,0);F=faces(rs)+[(st,raysupport(st))];q=[]
  for a,c in F:
   if t&~c:continue
   b=re(a,c&(~allk|t));k=miss(a,c&(~allk|t))
   if not(k&dead):q.append((b,k))
  q=list(set(q));return list(set((a|b,i|j)for ii,(a,i)in enumerate(q)for b,j in q[ii:]if not(i&j)))
 @lru_cache(None)
 def rule(e,f):
  i,j=E[e];a,b=E[f];return sign(sub(mul((4,0),mul(S[i][b],S[a][j])),mul(S[i][j],S[a][b])))<0
 @lru_cache(None)
 def compatibility(ID):
  z=C['X'][ID][2];coords=[0]*n;nrs=len(z);allr=(1<<nrs)-1;hitmiss=[0]*len(H)
  for k,(r,c)in enumerate(z):
   m=miss(r,c&~allk);b=1<<k
   for i in bits(m):hitmiss[i]|=b
   for i in bits(re(r,c&~allk)):coords[i]|=b
  return allr,hitmiss,coords
 us=[]
 for pr,V,js in raw:
  if len(pr)!=5:continue
  id0=maps[tuple(V)];allr,hitmiss,coords=compatibility(id0);p=od[tuple(pr)]
  for ji in js:
   m=dead=0;vs=[]
   for t,(r,c)in zip(pr,p['face_tuples'][ji][1]):
    if t in V:D=tuple(j for j in K if not(t>>j&1));vs.append((D,r,t));continue
    assert not(dead&miss(r,c));dead|=miss(r,c);m|=re(r,c)
   A,B=[twinsets(*v,dead)for v in vs];st=Counter();witnesses=Counter();open0=[];depthlim=int(os.environ.get('ICO_GRID_DEPTH','15'));nlim=int(os.environ.get('ICO_GRID_NODES','4000'))
   def test(A,B,depth):
    if len(A)>len(B):A,B=B,A
    st['nodes']+=1
    ma=reduce(and_,(v for u,v in A));mb=reduce(and_,(v for u,v in B))
    if ma&mb:st['minor_overlap']+=1;return
    aa=[(u,g)for u,g in A if not(g&mb)];bb=[(u,g)for u,g in B if not(g&ma)]
    if not aa or not bb:st['minor_empty']+=1;return
    if len(A)!=len(aa)or len(B)!=len(bb):return test(aa,bb,depth)
    U=dead|ma|mb;allow=allr^reduce(or_,(hitmiss[i]for i in bits(U)),0);need=full&~(m|reduce(or_,(u for u,v in A),0)|reduce(or_,(u for u,v in B),0))
    cand=bits(need);S0={i:allow&coords[i]for i in cand}
    if not allow or any(not S0[i]for i in cand):st['uncovered']+=1;return
    # Build incompatibility lazily, only on current suffix to reduce costs. Positive five-clique alone is used to reject a node.
    r0=sorted(cand,key=lambda i:S0[i].bit_count());rleft=None
    def clique(ls,w):
     nonlocal rleft
     if w==1:return ls[:1] or None
     for j,e in enumerate(ls):
      if len(ls)-j<w:break
      ng=[f for f in ls[j+1:]if not(S0[e]&S0[f])or rule(min(e,f),max(e,f))]
      if len(ng)<w-1:continue
      q=clique(ng,w-1)
      if q:return[e,*q]
     return None
    w=clique(r0,5)
    if w:st['exact_5_posterior_Radon']+=1;witnesses[tuple(w)]+=1;return
    if depth>=depthlim or st['nodes']>=nlim or len(A)==len(B)==1:st['not_closed']+=1;open0.append([len(A),len(B),len(cand),depth]);return
    # Balanced partitions by a physical coordinate of the marked coverage, otherwise an omitted minor, guarantee finite complete recursion.
    v=sum([[]],[])if False else max(range(len(B)),key=lambda i:B[i][0].bit_count());span=(reduce(or_,(r for r,g in B),0)^reduce(and_,(r for r,g in B)));bs=bits(span)
    if bs:
     take=min(bs,key=lambda i:abs(len(B)-2*sum((r>>i)&1 for r,g in B)));B0=[p for p in B if p[0]>>take&1];B1=[p for p in B if not(p[0]>>take&1)]
    else:B0,B1=B[:len(B)//2],B[len(B)//2:]
    assert B0 and B1;test(A,B0,depth+1);test(A,B1,depth+1)
   if A and B:test(A,B,0)
   print('K',K,'marked',V,'face',ji,'core options',len(A),len(B),'exact joint subtree audit',dict(st),'distinct quantitative Radon witnesses',len(witnesses),'remaining decision boxes',len(open0),flush=True);us.append([pr,V,ji,dict(st),open0,[[list(k),v]for k,v in witnesses.items()]])
 (h/f'polar_r2_3line_fourt_{tag}.json').write_text(json.dumps(us,separators=(',',':'))+'\n')
if __name__=='__main__':
 a,b=map(int,sys.argv[1:3])
 for i,(K,s)in enumerate(reps(4)):
  if i%b==a:go(K)
