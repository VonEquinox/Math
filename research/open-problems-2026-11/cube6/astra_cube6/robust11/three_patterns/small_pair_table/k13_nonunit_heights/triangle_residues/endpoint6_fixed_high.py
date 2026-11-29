"""Try the sparse 6x native upper family 11 five, two inverse 41 rows on34, one32 on01, four 221 rows with forced zero marginals. Positive only; all returned native values are exact."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'endpoint4_fixed_high.py').read_text().split("for g in ['four','q']:")[0]
s=s.replace('52+2*extra.get','78+3*extra.get')
a=s.index(' G=perm(group);orbs=[];kind=[]');b=s.index('\n for i,vs in enumerate(fams)',a)
s=s[:a]+''' G=[]
 for pm in itertools.permutations((2,5,6)):
  if group=='cyclic' and sum(pm[i]>pm[j]for i,j in itertools.combinations(range(3),2))%2:continue
  h=list(I)
  for i,v in zip((2,5,6),pm):h[i]=v
  G.append(h)
 orbs=[];kind=[]'''+s[b:]
a=s.index(' five=[r for r in fams[0]');b=s.index(" print('rare branch'",a)
s=s[:a]+''' Ag=[1,1,1,2,4,1,1];five=[r for i,n in enumerate(Ag)for z in range(n)for r in fams[0]if R[r][i]==-4];assert len(five)==11
 H41=[r for r in fams[1]if {R[r].index(0),R[r].index(-3)}=={3,4}];assert len(H41)==2
 todo=[];st=collections.Counter()
 for r32 in fams[2]:
  if {R[r32].index(-2),R[r32].index(-1)}!={0,1}:continue
  zz=np.array([3,3,0,1,3,0,0])-np.bincount([R[r].index(0)for r in H41],minlength=7)-(RR[r32]==-2)+(RR[r32]==-1)
  assert not np.any(zz%2);Ezero=zz//2;assert Ezero.min()>=0 and Ezero.sum()==4
  arr=[]
  for i,n in enumerate(Ezero):
   opts=[r for r in fams[4]if R[r].index(0)==i and all(tuple(R[r][j]for j in g)==R[r]for g in G)]
   arr.append(list(itertools.combinations_with_replacement(opts,n)))
  for zt in itertools.product(*arr):
   vv=five+H41+[r32]+sum(map(list,zt),[]);assert len(vv)==18;st['native upper orbits']+=1;vb=tt-W[:,vv].sum(axis=1)
   if any(vb[i]for i in range(len(vb))if i not in keep)or np.any(vb[keep]%div):continue
   b=vb[keep]//div
   if np.any((Hinv@b[ix])%fac):continue
   st['lower signed lattice pass']+=1
   if any(vb[i]>0 for i in range(22,57)):continue
   st['quartic nonpositive']+=1;todo.append((vv,b))\n'''+s[b:]
s=s.replace('117//len(o)','174//len(o)').replace('c.sum()!=128','c.sum()!=192').replace("'scale':4","'scale':6").replace("'h5-endpoint-scale4-fixedhigh.json'","'h5-endpoint-scale6-fixedhigh.json'").replace('scale4, 128 planes','scale6, 192 planes')
exec(s)
for g in ['full-three','cyclic']:
 if solve(g,[.1,.6,1.8]):break
