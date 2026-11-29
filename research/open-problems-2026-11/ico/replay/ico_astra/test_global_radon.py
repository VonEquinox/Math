"""Numerical width-12 positive control for the latent two-shore model. Use T from exact geometric factors, not merely legal maximums."""
from global_radon import *
from check_symmetry_controls import explicit,plus
from construct_ico import U,neg,dot,sub,O
from reflection_search import vs
import subprocess as sp
def test():
 from near_symmetric_support import rest,cat
 r=explicit();an=anchors(list(range(len(E))),12);left=set(range(12));perm=[]
 for x in an:
  l=min(l for l in left if rest[x]>>l&1);perm.append(l);left.remove(l)
 perm+=sorted(left,key=lambda k:tuple(bool(r[k][0]>>i&1)for i in range(32)))
 g=[]
 for base in ((O,(0,1),U),(O,(0,-1),U)):g.extend(base[i:]+base[:i]for i in range(3))
 btrue=[]
 for h in g:
  for s in(-1,1):btrue.append(sum(1<<j for j,v in enumerate(vs)if sub(plus(dot(h,v)),mul((s,0),dot(h,v)))!=O))
 path='/tmp/ico_radon_w12_control.cnf';T,P,br=run(path,4,'union','sparse',12);c=[br]
 for l,k in enumerate(perm):
  a,b=r[k];assert (b&btrue[k])==btrue[k]
  c +=[(1+i*12+l)*(1 if a>>i&1 else -1)for i in range(32)]+[(1+(32+j)*12+l)*(1 if b>>j&1 else -1)for j in range(30)]
  c.extend(z[l]for z in T[0])
  c.extend(z[l]*(1 if any(btrue[k]>>i&1 for i in p)else -1)for p,z in zip(vc,T[1]))
 head,raw=Path(path).read_bytes().split(b'\n',1);n,k=map(int,head.split()[2:]);Path(path).write_bytes(f'p cnf {n} {k+len(c)}\n'.encode()+raw+b''.join(f'{v} 0\n'.encode()for v in c))
 tool=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';res=sp.run([str(tool),'-q',path],capture_output=True);assert res.returncode==10;print('PASS: width12 true factors, both true midpoint supports and all enlarged rectangles pinned, A shore rank1; latent-support Radon branch is SAT',flush=True)
if __name__=='__main__':test()
