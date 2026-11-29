"""True graph+rare rows with unrestricted number of 221 triples, using maxima on each of the 35 actual signed quartic coordinates *only as necessary* until all true rows are determined. No previous global hole classification used unless opt explicitly says 'known974'."""
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement
from functools import lru_cache
import sys,json,ast
p=Path(__file__).resolve().parent;exec((p/'transfer_true_completion.py').read_text().split("if __name__=='__main__':")[0]);ed={}
for i in I:ed[i]=tuple(rr for rr in F[4]if Rc[rr][i]==0);assert len(ed[i])==15
emx={i:tuple(max(F4[r][j]for r in es)for j in range(35))for i,es in ed.items()}
@lru_cache(None)
def hrows(e,c,U):
 out=[]
 for cc in combinations_with_replacement(F[2],c):
  v=[k-sum(C32[r][i]for r in cc)for i,k in enumerate(U)]
  if min(v)<0:continue
  for es in combinations_with_replacement(I,e):
   p=v.copy()
   for i in es:p[i]-=2
   if min(p)<0:continue
   out.append((cc,es,tuple(j for j,n in enumerate(p)for _ in range(n))))
 return out
@lru_cache(None)
def complete_slots(src,sg):
 j=len(src)//2;L,B=part(src[:j]),part(src[j:]);out=set()
 for s,x in L.items():
  y=B.get(sg^s,())
  for a in x:
   for b in y:out.add(tuple(sorted(a+b)))
 return tuple(sorted(out))
def run(h,rad,mode):
 src=p/f'h5-uprate-h{h}-r{rad}-{sys.argv[3]}.jsonl';st=Counter();N=0;E4opt={}
 for idx,l in enumerate(src.open()):
  up,dn,a,b,c,e,A,U,graph=json.loads(l)
  if mode=='remaining13'and(a,b,c,e)not in((0,2,2,1),(0,3,0,4),(1,2,0,3)):continue
  st['targets+type']+=1
  G=[rr for i,m in enumerate(A)for _ in range(m)for rr in F[0]if Rc[rr][i]==-4];tar=None;sh=27-4*a-3*(b+c)-2*e;zz=32-a-b-c-e-sh;ds=[(d,sh-2*d,zz+d)for d in range(sh//2+1)if zz+d>=0];assert ds
  for cs,es,base41 in hrows(e,c,tuple(U)):
   assert len(base41)==b;z=graph^xor(g32[r]for r in cs);rr41=complete_slots(base41,z)
   for b41 in rr41:
    st['real graph and slots']+=1
    if tar is None:tar=true_tar(h,up,dn)
    hib=G+list(cs)+list(b41);exbase=hib+[ed[i][0]for i in es]
    if not all(t-sum(F6[r][j]for r in exbase)==0 for j,t in enumerate(tar[3])):st['no sixth']+=1;continue
    assert all((t-sum(F4[r][j]for r in exbase))%16==0 for j,t in enumerate(tar[2]))
    v=[t-sum(F4[r][j]for r in hib)for j,t in enumerate(tar[2])];sufs=[(0,)*35]
    for i in reversed(es):sufs.append(tuple(q+w for q,w in zip(sufs[-1],emx[i])))
    def assign(v,at,lowid,rows):
     if any(z>yy for z,yy in zip(v,sufs[len(es)-at])):return
     if at==len(es):
      st['real quartic sign']+=1
      try:low(idx,tar,hib+rows,st,ds)
      except RuntimeError as err:
       assert str(err).startswith('REAL WITNESS ');rs=ast.literal_eval(str(err).split('REAL WITNESS ',1)[1]);assert len(rs)==32;(p/f'h5-positive-transfer-h{h}-r{rad}.json').write_text(json.dumps({'height':h,'rows':rs,'up':up,'down':dn},separators=(',',':')));print('TRUE actual height',h,'transfer',rad,'native',len(rs),'all128',flush=True);raise SystemExit(0)
      return
     for zt,r in enumerate(ed[es[at]]):
      if zt<lowid:continue
      assign([a-b for a,b in zip(v,F4[r])],at+1,zt if at+1<len(es)and es[at]==es[at+1]else 0,rows+[r])
    assign(v,0,0,[])
  if idx%1500==1499:print('interim',h,rad,idx+1,dict(st),flush=True)
 print('COMPLETE original true higher transfer NO',h,rad,'scope',mode,'statistics',dict(st),flush=True)
if __name__=='__main__':
 for s in sys.argv[1].split(','):h,r=map(int,s.split(':'));run(h,r,sys.argv[2]if len(sys.argv)>2 else'all')
