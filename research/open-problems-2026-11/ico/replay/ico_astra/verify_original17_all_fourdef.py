"""Independent forward-order physical cone-face closure, second split prime and reverse mask tie breaks, independent component counting of exact endpoint graphs. No unknown real parameter is reduced modulo a prime. Only the coefficient determinant screen uses it."""
from original17_all_fourdef import *
from gamma_dd_census import catalog
from functools import lru_cache
from collections import Counter
import os,shutil
@lru_cache(None)
def forward(d):return catalog(d,'/tmp/ico_gam_dd')[0]
def fresh(d):
 D=tuple(d);tag='_'.join(map(str,d));f0=h/('original17_fourdef_'+tag);home=h/'original17_fourdef_independent'/tag;home.mkdir(exist_ok=True,parents=True)
 setup=reb(om.setup,[('assert len(J)==9 and J[:4]==list(range(4))and J[-2]>=11','assert len(J)in (8,9)and J[:4]==list(range(4))and J[-1]>=11'),('len(ref(A1)[0])==2','len(ref(A1)[0])==len(J)-7'),('for t in range(5)','for t in range(len(J)-4)'),('f\'original_double_{k}_native.dat\'','"native.dat"'),('f\'original_double_{k}_basis.json\'','"basis.json"')],{'h':home})
 make=reb(rf.make,[('D=(0,1,2,3);X,I=setup(D)','D=D0;X,I=setup(D)'),('ids==list(range(9))','ids==list(range(len(X[0])))'),('(5-len(hs)','(len(X[0])-4-len(hs)'),('5-len(t)for t in Z','len(X[0])-4-len(t)for t in Z'),('reversed(A0)','A0 '),('sorted(alt(D))','sorted(alt(D),reverse=True)')],{'h':home,'D0':D,'setup':setup,'alt':forward})
 make();dim=len((home/'native.dat').read_text().splitlines()[1].split())//2
 F='original17_true_highface_masks.json'
 key=lambda z: sorted((v['mask'],v['h'])for v in json.loads(z.read_text()))
 if d!=(0,1,2,3):assert key(home/F)==key(f0/F)
 else: assert key(home/F)==key(h/F)
 # choice of another split prime does not depend on the physical true slope. 
 prime=241;phi=next(x for x in range(prime)if x*x%prime==(x+1)%prime)
 addition=reb(mm.plus,[],{'P':prime})
 match=reb(mm.go,[('len(H)>4','len(H)>=dim'),('len(H1)<5','len(H1)<dim'),('if rank==5:','if rank==dim:'),('5-len(v)for v in Q','dim-len(v)for v in Q'),('(-z[0].bit_count(),z)','(-z[0].bit_count(),-z[0])')],{'h':home,'dim':dim,'plus':addition,'P':prime,'root':phi});match()
 s=inspect.getsource(ff.go).replace('original_double_0_1_2_3_native.dat','native.dat')
 a=s.index('  M={}');b=s.index(' Z=json.loads',a)
 s=s[:a]+"""  G={};visited=set();ret=4
  for x,y in P:G.setdefault(x,[]).append(y);G.setdefault(y,[]).append(x)
  for u in G:
   if u in visited:continue
   component={u};Q=[u]
   for v in Q:
    for w in G[v]:
     if w not in component:component.add(w);Q.append(w)
   visited|=component;deg=sum(len(G[v])for v in component);assert deg%2==0;ret+=min(len(component),deg//2)
  return ret
"""+s[b:]
 s=s.replace('assert len(B)==2;F=set()', 'assert len(B)==2,(D0,len(B));F=set()').replace("assert w<0 or w>17,(i,t,w,'WHOLE OPEN INTERVAL')","assert w<0 or w>17,(D0,i,t,w,'WHOLE OPEN INTERVAL')").split(' assert len(W1)==1;')[0]+""" assert len(W1)==int(D0==(0,1,2,3)),(D0,W1)
 if W1:assert next(iter(W1))==can(((1,0),(-1,-1),(-1,-1),(2,0),(-2,-2)))
 (h/'independent.json').write_text(json.dumps(dict(D=D0,points=len(W1),spans=len(Z),points_checked=sum(occ.values()),boundary=sum(rays.values()),open=sum(op.values())))+'\\n')
 print('PASS alternate exact real four-defect native geometry',D0,'isolated',occ,'pencil endpoints',rays,'pencil open cells',op,'genuine <=17 points',len(W1),flush=True)
"""
 ns={};exec(s,dict(ff.go.__globals__,h=home,D0=D),ns);ns['go']()
if __name__=='__main__':
 if len(sys.argv)>1:fresh(tuple(map(int,sys.argv[1].split('_'))))
 else:
  old=get();hs=[(h/'original17_fourdef_independent'/('_'.join(map(str,D)))/'independent.json')for D,_,_ in old]
  for (D,_,_),f in zip(old,hs):
   if not f.exists():fresh(D)
   q=json.loads(f.read_text());assert q['D']==list(D)and q['points']==int(D==(0,1,2,3))
  print('PASS independently reconstructed all',len(hs),'orbits of',sum(n for D,n,k in old),'true native four-defect supports; only one projective physical height in one 15-fold orbit, any 17-point representative has xc 12. No bound is claimed for >=5 actual defects here.',flush=True)
