"""Opposite order physical geometry for the common 2x4 grid + two genuine antipodes; independent target-side extremal-ray closure. Four anchors from reconstructed exterior/ideal maps, actual integer kernel and exact golden role demands."""
from nine_five_antipode_k24 import expand
from verify_ten_seven_all_roles import alt
from ten_seven_three_pair_box import *
from ten_seven_role_quota import E
from itertools import chain,combinations
from math import lcm
def run():
 D=(0,1);H=3;gp=[tuple(g[i+32]for i in range(30))for g in G];gp=[g for g in gp if {g[0],g[1]}=={0,1}];t=expand();roots={canonical(p,gp)for p in t if not(set(D)&{v for a in p for v in a})};assert len(roots)==1061;L=json.loads((h/'nine_five_k24_boxes.json').read_text());C,W,_=prepare(D);Y=alt(D)
 # Independent feasibility sign from all necessary native zero sets, reversing the input row order. H and X signs may simultaneously be reversed.
 import subprocess
 z=[A[j]for j in reversed(range(30))if j not in D];rayprog=list(map(int,subprocess.run(['/tmp/ico_gdd_coords'],input=' '.join(map(str,[len(z),*(i for rr in z for i in rr)])),text=True,capture_output=True,check=True).stdout.split()));ray=[]
 for u in range(rayprog[0]):
  m,*v=rayprog[3+33*u:36+33*u];a=sum(i*j for i,j in zip(A[0],v));sg=(a>0)-(a<0)
  if sg:ray.append((m,sg))
 st=Counter();C0=Counter()
 for p in sorted(roots):
  nn,ff=zip(*p);positive=lambda js:{sg for m,sg in ray if all(not(m&B[j])for j in js)};q=positive(nn)&positive(ff)
  for pa in p:q&={-s for s in positive(pa)}
  k=' '.join(str(i)for a in p for i in a)
  if not q:assert k not in L;st['face']+=1;continue
  v=L[k];b=t[p];st[v[0]]+=1
  if v[0]=='contradiction':assert check(C,b,[(i,F(r))for i,r in v[1]])<0;continue
  assert v[0]=='open';F0=tuple(sorted([*D,*(j for a in p for j in a)]));Z=alt(F0);n0=sum(1<<i for i,j in p);n1=sum(1<<j for i,j in p);m=n0|n1;bb=[(1<<i)|(1<<j)for i,j in p]
  for u,v in combinations(range(4),2):
   a,b0=[i for i in range(4)if i not in(u,v)];P=[(Y,n0,n1|H,1),(Y,n1,n0|H,1),(Z,bb[u]|bb[v],m^(bb[u]|bb[v]),1),(Z,bb[u],m^bb[u],1),(Z,bb[v],m^bb[v],1),(Z,bb[a],m^bb[a],2),(Z,bb[b0],m^bb[b0],2),(Z,0,m,2)];f=h/'nine_five_k24_antipode_quota'/('_'.join(map(str,[*(j for pa in p for j in pa),u,v]))+'.json');c=json.loads(f.read_text());s=c['status'];w=[(E[i],F(q))for i,q in c['w']];den=lcm(*(x.denominator for e,x in w));w=[(e,int(den*x))for e,x in w];qs=[]
   for A0,must,drop,cnt in P:
    vs=[sum(x for(i,j),x in w if r>>i&1 and ll>>j&1 and not(drop>>j&1))for r,ll in A0 if ll&must==must and ll&~drop];qs.append(cnt*max(vs)if vs else None)
   if s=='strict':assert sum(x for e,x in w)>sum(qs)
   elif s=='none':assert None in qs
   C0[s]+=1
 print('PASS opposite all-real four-pair golden joint model and exact eight-role quotas',st,C0,flush=True)
if __name__=='__main__':run()
