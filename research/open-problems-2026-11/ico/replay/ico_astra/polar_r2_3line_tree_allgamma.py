"""The seventeen surviving true line-tree shape envelopes have only one or two joint extremal rays. Reconstruct these exact vectors over Q(phi); then for each of two virtuals v, solve a+b=sum(lambda_i v_i), a,b in Gamma_D, lambda>=0. Its two nonbalanced sheets must also obey the independently certified rank-ten-minor occupancy room. This is far tighter than treating every row-compatible partially balanced vector as available. Outside labels have four components and may not miss any minor a marked label misses."""
from polar_r2_3line_mincap_tree import *
from polar_rankone_four_line_cones import shape,pre,dd as JDD,one,neg
from polar_rankone_four_line import sumq,sub,add,div,sign,ref,ker
from polar_ranktwo4L_square_split import split
from polar_rankone_five_bands import keyq
def qdot(x,y):return sumq(mul(a,b)for a,b in zip(x,y)if a!=O and b!=O)
@lru_cache(None)
def basis0():
 _,_,m,V=pre([]);ix=ref(list(zip(*V)))[0];return [V[i]for i in ix]
def shapef(K,pr,F):
 H=shape(K,pr,basis0());assert H
 B,rows,zs,I,si=H;v=JDD(I,len(B));j0={l:j for j,l in si};shape0=[]
 for r in v:
  ar=[tuple(qdot(row,r)for row in rows[l])if l not in j0 else tuple(S[i][j0[l]]for i in range(30))for l in range(len(pr))];masks=[sum(1<<i for i,v in enumerate(u)if v!=O)for u in ar];
  if all(not(m&~e[0])for m,e in zip(masks,F)):shape0.append(ar)
 assert 1<=len(shape0)<=2;return shape0
def nr(v):
 p=next(x for x in v if x!=O);return tuple(div(z,p)for z in v)
@lru_cache(None)
def sheets(V,D):
 ra=sum(1<<i for i in range(30)if any(v[i]!=O for v in V));js=list(bits(ra));V=tuple(sorted(set(nr(x)for x in V if any(v!=O for v in x))));assert V and len(V)<=2
 keep={i for j in Bc if j not in D for i in Bc[j]};B=ker([[row[i]for i in js]for k,row in enumerate(Bal)if k in keep]);tr=list(zip(*B));d=len(B)+len(V);I=set();O0=(O,)*len(V)
 for ii,r in zip(js,tr):
  I.add(tuple(r)+O0);I.add(tuple(neg(v)for v in r)+tuple(v[ii]for v in V))
 for k in range(len(V)):
  I.add((O,)*len(B)+tuple(one if i==k else O for i in range(len(V))))
 T=JDD(I,d);NN=len(T);M=[[],[]];bad=0
 for k,v in enumerate(T):
  h=[sumq(mul(a,v[len(B)+u])for u,w in enumerate(V)if(a:=w[i])!=O)for i in range(30)];a=[O]*30
  for r,j in zip(tr,js):a[j]=qdot(r,v[:len(B)])
  b=[sub(x,y)for x,y in zip(h,a)];assert all(sign(x)>=0 for x in a+b);M[0].append(sum(1<<i for i,w in enumerate(a)if w!=O));M[1].append(sum(1<<i for i,w in enumerate(b)if w!=O))
  if any(qdot(Bal[i],a)!=O for j in D for i in Bc[j]):bad|=1<<k
 if not bad:return []
 pm=[ [sum(1<<k for k,r in enumerate(ls)if not(r&z))for z in [sum(1<<l for l in range(30)if S[l][j]==O)for j in range(32)]]for ls in M]
 allr=(1<<NN)-1;todo=[allr];done={allr};out=set()
 for t in todo:
  if not(t&bad):continue
  w=[]
  for a,co in zip(M,pm):
   r=reduce(or_,(a[i]for i in bits(t)),0);c=sum(1<<j for j,v in enumerate(co)if not(t&~v));w.append((r,c))
  if all(r for r,c in w):out.add(tuple(sorted(w)))
  for v in set(pm[0]+pm[1]):
   y=t&v
   if y and y not in done:done.add(y);todo.append(y)
 print('joint partially balanced two-sheet cone over',len(V),'actual balanced directions; bad physical targets',D,'dimension',d,'extremal rays',len(T),'true paired target envelopes',len(out),flush=True);return sorted(out)
def solve(K):
 K=tuple(K);tag='_'.join(map(str,K));X=json.loads((h/f'polar_r2_3line_minor_{tag}.json').read_text());G0=json.loads((h/f'polar_r2_common_{tag}.json').read_text());gi={tuple(v):k for v,k in G0['tag']};Q=old(K);od={Q[z['p']]:z for z in json.loads((h/f'polar_four_tree_{tag}.json').read_text())['profiles']};od.update({tuple(p):q for p,q in json.loads((h/f'polar_r2_3line_extra_{tag}.json').read_text())});E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];n=len(E);full=(1<<n)-1;allk=sum(1<<j for j in K);fn=h/f'polar_r2_3line_tree_allG_{tag}.json';out=[]
 @lru_cache(None)
 def rec(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
 @lru_cache(None)
 def cap(V,i,j):
  R=[r for r in V if r[i]!=O]
  if not R:return O
  return min((mul(S[k][j],max((div(r[i],r[k])for r in R),key=keyq))for k in range(30)if all(r[k]!=O for r in R)),key=keyq)
 for pr,V,idxs in X['keep']:
  if len(pr)==4:continue
  id0=gi[tuple(V)];globalr=menu(K,'/tmp/ico_polar_dd')[0];M0=[];Y=[]
  for r,c in globalr:
   m=rec(r,c&~allk);b=miss(r,c&~allk);M0.append(m);Y.append(b)
  nc_rect=len(M0);fullrect=(1<<nc_rect)-1;bycell=[0]*n;badbyminor=[0]*len(H)
  for kh,(mask,mm)in enumerate(zip(M0,Y)):
   b=1<<kh
   for i in bits(mask):bycell[i]|=b
   for i in bits(mm):badbyminor[i]|=b
  @lru_cache(None)
  def allowed(dead0):return fullrect^reduce(or_,(badbyminor[i]for i in bits(dead0)),0)
  for jj in idxs:
   f=od[tuple(pr)]['face_tuples'][jj][1];u=shapef(K,pr,f);U=[tuple(sorted(set(nr(a[l])for a in u if any(t!=O for t in a[l]))))for l in range(5)];real=[l for l,t in enumerate(pr)if t not in V];dead=reduce(or_,(miss(*f[l])for l in real),0);LB=[sub(S[i][j],sumq(cap(U[l],i,j)for l in real if f[l][1]>>j&1))for i,j in E];possible=sum(1<<k for k,v in enumerate(LB)if sign(v)<=0);part=[]
   @lru_cache(None)
   def radon(e,g):
    i,j=E[e];a,b=E[g];return sign(sub(mul((4,0),mul(S[i][b],S[a][j])),mul(LB[e],LB[g])))<0
   for l,t in enumerate(pr):
    if t not in V:continue
    D=tuple(j for j in K if not(t>>j&1));ls=sheets(U[l],D);sl=[]
    for (r1,c1),(r2,c2)in ls:
     c1&=~allk|t;c2&=~allk|t;b1,b2=miss(r1,c1),miss(r2,c2)
     if (b1|b2)&dead or b1&b2:continue
     sl.append((rec(r1,c1)|rec(r2,c2),b1|b2))
    part.append(sorted(set(sl)))
   a,b=part;sets={(full&~(possible|r|s),dead|x|y)for r,x in a for s,y in b if not(x&y)};print('begin physical',K,pr,V,jj,'joint tree rays',len(u),'remaining true split families',len(a),len(b),'distinct joint requirements',len(sets),flush=True)
   st=Counter();left=[];memo={};W=[]
   for need,dd0 in sets:
    ar=allowed(dd0);p=list(bits(need));Tb={i:ar&bycell[i]for i in p}
    if not ar or any(not t for t in Tb.values()):st['support_global']+=1;continue
    # May receive some real marked mass, but the actual outside sum is >=LB[e], not S[e]. Cauchy for normalized posterior distributions therefore bounds each cross inner product by the cross slack product divided by LB[e]LB[f].
    p.sort(key=lambda i:Tb[i].bit_count())
    def clique(v,q):
     if q==1:return [v[0]]if v else None
     for k,i in enumerate(v):
      if len(v)-k<q:break
      l=[a for a in v[k+1:]if not(Tb[a]&Tb[i])or radon(min(a,i),max(a,i))];u1=clique(l,q-1)
      if u1:return [i,*u1]
     return None
    zz=clique(p,5)
    if zz:st['five_joint_posterior']+=1;W.append(tuple(zz));continue
    left.append((need,dd0));st['left']+=1
   print('RESULT',K,'virtual',V,'physical face',jj,'exact shape support capacity',dict(st),flush=True);out.append([pr,V,jj,len(sets),dict(st),[[str(a),str(b)]for a,b in left],[[list(c),i]for c,i in sorted(Counter(W).items())]]);fn.write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':
 a,b=map(int,sys.argv[1:3])
 for i,(K,s)in enumerate(reps(4)):
  if i%b==a:solve(K)
