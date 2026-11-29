"""Given exact labelled Hamming layer transfers and locally allowed upper types, join the full true 41/32 graph signatures. Recovery uses original Walsh profiles at orders 6,4,2; finally all 128 points are checked. Rejecting everything inside a transfer radius is not a global theorem."""
from pathlib import Path
from collections import defaultdict
import sys,json
p=Path(__file__).resolve().parent;exec((p/'monotone_upper_final17.py').read_text().rsplit('\ngo()',1)[0]);H0=H;E=P
stars=[sum(1<<j for j,e in enumerate(E)if i in e)for i in I];g32={r:1<<E.index(tuple(sorted((Rc[r].index(-2),Rc[r].index(-1)))))for r in F[2]};pay={r:(1<<E.index(tuple(sorted((Rc[r].index(0),Rc[r].index(-3))))))^stars[Rc[r].index(-3)]for r in F[1]}
def xor(xs):
 z=0
 for v in xs:z^=v
 return z
@lru_cache(None)
def part(ls):
 out=defaultdict(list);L=[[r for r in F[1]if Rc[r][j]==0]for j in ls]
 for v in product(*L):
  if any(v[j]>v[j+1]and ls[j]==ls[j+1]for j in range(len(ls)-1)):continue
  out[xor(pay[r]for r in v)].append(v)
 return out
def true_tar(h,up,dn):
 vals=base.copy();vals[S.index((0,1))]=h
 for t in up:vals[28+t]+=1
 for t in dn:vals[28+t]-=1
 def sc(q):return 2*sum(v*(1-2*((mask(s)&q).bit_count()%2))for v,s in zip(vals,S))
 return [sc(0),[sc(mask(v))for v in E],[sc(v)for v in QQ],[sc(mask(v))for v in combinations(I,6)],vals]
def drive(h,r,src,fp):
 st=Counter();highcome=0;candidates=[]
 for idx,ln in enumerate(src.open()):
  up,dn,a,b,c,e,A,U,sg=json.loads(ln);assert e<=1;st['profile+type']+=1;G=[rr for i,m in enumerate(A)for _ in range(m)for rr in F[0]if Rc[rr][i]==-4];seen=set();tar=None
  for rest,no in oriented(e,c,tuple(U)):
   assert sum(no)==b;z=sg^xor(g32[i]for i in rest if i in g32);L=tuple(j for j,n in enumerate(no)for _ in range(n));v=len(L)//2;A1,B1=part(L[:v]),part(L[v:])
   for s,xx in A1.items():
    yy=B1.get(z^s,())
    for ll in xx:
     for rr in yy:
      allr=tuple(sorted(G+list(rest)+list(ll)+list(rr)))
      if allr in seen:continue
      seen.add(allr);st['quartic graph']+=1
      if tar is None:tar=true_tar(h,up,dn)
      if not all(t-sum(F6[rr][j]for rr in allr)==0 for j,t in enumerate(tar[3])):st['sixth impossible']+=1;continue
      # Independent m=16 native comparison, not omitted by use of graph hash.
      assert all((t-sum(F4[rr][j]for rr in allr))%16==0 for j,t in enumerate(tar[2]));y0=27-4*a-3*(b+c)-2*e;z0=32-a-b-c-e-y0;ds=[(d,y0-2*d,z0+d)for d in range(y0//2+1)if z0+d>=0]
      fp.write(json.dumps([idx,up,dn,list(allr),ds],separators=(',',':'))+'\n')
  if seen:st['admissible profiles']+=1
 print('PASS graph and sixth-order genuine upper stage',h,r,dict(st),flush=True)
def runlow(h,r,f):
 total=Counter()
 for l in f.open():
  idx,up,dn,allr,ds=json.loads(l);tar=true_tar(h,up,dn);st=Counter()
  try:low(idx,tar,allr,st,ds)
  except RuntimeError as x:
   import ast
   assert str(x).startswith('REAL WITNESS ');rows=ast.literal_eval(str(x).split('REAL WITNESS ',1)[1]);assert len(rows)==32
   (p/f'h5-positive-transfer-h{h}-r{r}.json').write_text(json.dumps({'height':h,'rows':rows,'up':up,'down':dn},separators=(',',':')));print('TRUE actual height',h,'transfer radius',r,'length native',len(rows),'path document',flush=True);return
  total+=st
 print('PASS ALL original unit-plane terminal no within stated transfer fibre',h,r,dict(total),flush=True)
if __name__=='__main__':
 for s in sys.argv[1].split(','):
  h,r=map(int,s.split(':'));src=p/f'h5-uprate-h{h}-r{r}.jsonl';ex=p/f'h5-uprate-quartic-h{h}-r{r}.jsonl'
  if len(sys.argv)<3 or sys.argv[2]!='low':
   with ex.open('w')as o:drive(h,r,src,o)
  if len(sys.argv)<3 or sys.argv[2]!='high':runlow(h,r,ex)
