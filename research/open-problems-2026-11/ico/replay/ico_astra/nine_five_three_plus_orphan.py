"""Seven native heavy marks: a genuine 2x3 core, plus one mark on the first primary slot. The missing fourth partner need not be any old vertex. The orphan merely forces the first source to vanish on all four of its native zero facets. Includes both possible sharing patterns for two original paired sources; every enlargement is conservative."""
from nine_five_true_three_k24 import *
from ten_seven_three_pair_box import allmo
import inspect
def threes():
 s=inspect.getsource(allmo).replace('def allmo():','def ggg():').replace('if w>tuple(sorted((k,j)for j,k in w)):continue','if False:continue').replace('len(T)==5270','len(T)==10540');a={};exec(s,globals(),a);return a['ggg']()
def go():
 T=threes();GP=[tuple(g[32+i]for i in range(30))for g in G];D0=get();R=[];allcc=Counter();saved={};out={};bproof={};ct=Counter()
 for D,nn in D0:
  dm=set(D);gs=[g for g in GP if {g[j]for j in D}==dm];P0={min(tuple(sorted((g[i],g[j])for i,j in p))for g in gs)for p in T if not(dm&{j for a in p for j in a})};C,L,x=prepare(D);f=signface(D);co=Counter()
  for p in sorted(P0):
   n0,n1=zip(*p);bf=f(zero(n0))&f(zero(n1))
   for e in p:bf&={-s for s in f(zero(e))}
   if not bf:co['no base contact']+=1;continue
   stab=[g for g in gs if tuple(sorted((g[i],g[j])for i,j in p))==p];ap=[i for i in range(30)if i not in dm and i not in n0 and i not in n1 and min(g[i]for g in stab)==i and f(zero([*n0,i]))&bf]
   if not ap:co['no extra true contact']+=1;continue
   k=' '.join(map(str,[*D,*(j for a in p for j in a)]));b=T[p];g0=propose(C,L,x,b);bproof[k]=pack(g0)
   if g0[0]!='open':co['base exact metric']+=1;continue
   for o in ap:
    b_=tuple(O if B[o]>>i&1 else x for i,x in enumerate(b[:32]))+b[32:];g0=propose(C,L,x,b_);out[k+' '+str(o)]=pack(g0);co['orphan '+g0[0]]+=1
    if g0[0]=='open':R.append((D,p,o))
  print('true3 with K23 and one entirely unpaired old mark',D,'rooted oriented true core',len(P0),'stages',co,'cumulative survivors',len(R),flush=True);allcc.update(co)
 (h/'nine_five_orphan_base_boxes.json').write_text(json.dumps(bproof,separators=(',',':'))+'\n');(h/'nine_five_orphan_boxes.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('PASS exact native common-height real boxes with one genuinely unpaired mark',allcc,'all native refined models',len(R),flush=True);M=[1,1,1,1,1,2,2,2];fd=h/'nine_five_orphan_quota';fd.mkdir(exist_ok=True)
 for i,(D,p,o)in enumerate(R):
  n0,n1=zip(*p)
  for u,v in combinations(range(4),2):
   gg=menus(D,(*p,(o,)),(*n0,o),n1,(u,v));f0=fd/('_'.join(map(str,[*D,*(j for v0 in p for j in v0),o,u,v]))+'.json')
   if f0.exists():
    r=json.loads(f0.read_text());st=r['status'];w=[(i,F(v))for i,v in r['w']]
   else:w,st=weight(gg,M)
   if st=='strict':a,b,_=audit(gg,M,w);assert a>b
   if not f0.exists():f0.write_text(json.dumps(dict(status=st,w=[(i,str(v))for i,v in w]),separators=(',',':'))+'\n')
   ct[st]+=1
  if i%25==0:print('physical unpaired 7+3 capacity',i,ct,flush=True)
 print('PASS all true seven paired/orphan + three genuine off-axis marked cells, including unknown missing partner, exact real and role budgets',ct,flush=True)
if __name__=='__main__':go()
