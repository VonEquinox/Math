"""Single dubious p=11 rank-four residue family at width19. Enumerate EVERY distinct exact intersection of allowed Q(phi) face spans above this orbit, not just one hoped-for lift. For any actual rank-four stack its unique real direction must appear; test exact normalized positive/negative endpoint graphs at every resulting line. No restriction on the original unknown real heights."""
from polar_b19_geometry import *
from polar_threelevel_pencils import data,keyq
from itertools import combinations
def runx(rep):
 p=11;w,ms,dc,axes,dr,fx=build(11,4,True);X=json.loads(Path('polar_balanced_equivariant_p11r4.json').read_text());q0=next(C for i,n,C in X['orbits']if i==rep);norm=lambda r:tuple(div(x,next(x for x in r if x!=O))for x in r)
 def rb(A):
  if not A:return ()
  piv,z=ref(A);return tuple(tuple(q)for q in z[:len(piv)])
 A=sorted({rb(ker([v for v,m in zip(w,ms)if not(m&~dc[c])]))for c in q0});print('RESIDUE',rep,'real distinct span annihilators at exceptional residue',len(A),Counter(map(len,A)),flush=True)
 st={()};pending=[()];line=set();hist=Counter()
 while pending:
  z=pending.pop()
  for a in A:
   if not a:continue
   t=rb(z+a)
   if len(t)>4 or t in st:continue
   st.add(t)
   if len(t)==4:
    k=ker(t);assert len(k)==1;line.add(norm(k[0]));continue
   pending.append(t)
 print('complete algebraic matroid closure',Counter(map(len,st)),'unique exact isolated directions',len(line),flush=True)
 Ax,U,L=data();Z=[sum(1<<v for v in range(30)if S[v][j]==O)for j in range(32)];rr=[[None if S[i][j]==O else tuple(div(U[t][i],S[i][j])for t in L[j])for i in range(30)]for j in range(32)]
 def width(beta):
  be=(*beta,O);d=[{},{}];E=[]
  for j,v in enumerate(rr):
   vv=[None if r is None else sumq(mul(a,b)for a,b in zip(be,r))for r in v];vr=[s for s in vv if s is not None];mn=min(vr,key=keyq);mx=max(vr,key=keyq);assert mn!=mx;h=[]
   for s,t in enumerate((mn,mx)):
    ic=Z[j]|sum(1<<i for i,v in enumerate(vv)if v==t);jj=sum(1<<i for i,z in enumerate(Z)if not(z&~ic));d[s].setdefault(jj,len(d[s]));h.append(d[s][jj])
   E.append(tuple(h))
  assert len(set(E))==32;C=[set()for _ in range(len(d[0])+len(d[1]))]
  for i,j in E:j+=len(d[0]);C[i].add(j);C[j].add(i)
  rem=set(range(len(C)));g=[]
  while rem:
   a=next(iter(rem));rem.remove(a);u=[a];m=0
   for a in u:
    m+=len(C[a]);y=rem&C[a];u.extend(y);rem-=y
   g.append((len(u),m//2))
  return sum(min(v)for v in g),tuple(map(len,d)),g
 kept=[]
 for z in line:
  # Only when actual real rank-four stack reduces to the precise tested one-dimensional modular kernel can its primitive exact vector reduce to rep 127. Filtering unnecessary; in case the selected rows also have other known modular directions, report literal non-cut / mixed counts.
  width0,g,r=width(z);levels=len(set((*z,O)));hist[levels,width0]+=1
  if levels>=5 and width0<=20:kept.append((z,width0,g,r))
 print('fixed real slope exact counts (coefficient levels, minimum width)',dict(sorted(hist.items())),'five-or-more levels width<=20',kept,flush=True)
 if not kept:print('PASS all rank-four collisions at residue',rep,'with five or more levels have width at least 21; no numerical discretization.',flush=True)
 (Path(__file__).resolve().parent/f'polar_b20_collision{rep}.json').write_text(json.dumps({'span_count':len(A),'closure':dict(Counter(map(len,st))),'lines':[[[[str(x),str(y)]for x,y in t],width(t)[0]]for t in sorted(line)],'survive':len(kept)},separators=(',',':'))+'\n')
if __name__=='__main__':runx(int(sys.argv[1]))
