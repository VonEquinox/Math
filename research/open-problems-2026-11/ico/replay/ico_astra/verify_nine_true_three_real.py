"""Separate computation for D=three genuine defects, 2x4 complete or 2x3 plus one unpaired true target. Reconstruct strict face constraints as sets of source errors; rebuild all exact golden box Farkas and all role capacities with the opposite Galois closure from stored nonnegative ray data."""
from nine_five_true_three_k24 import *
from nine_five_three_plus_orphan import threes
from verify_ten_seven_all_roles import alt
from ten_seven_role_quota import E
from itertools import combinations
import sys
def cbox(g,C,L,b):
 s=g[0]
 def rr(x):return [(i,F(q))for i,q in x]
 if s=='contradiction':assert check(C,b,rr(g[1]))<0
 elif s=='zero':
  t=g[1];assert check(C,b,rr(g[2]),L[t])<=0 and check(C,b,rr(g[3]),[-v for v in L[t]])<=0
 else:assert s=='open'
 return s
def rawroles(D,P,near,far,u,v,fd,key):
 J=tuple(sorted([*D,*near,*far]));Z=alt(J);R=alt(tuple(D));x=sum(1<<j for j in near);y=sum(1<<j for j in far);m=x|y;dm=sum(1<<j for j in D);X=[sum(1<<t for t in p)for p in P];a,b=[i for i in range(4)if i not in(u,v)];rr=[(R,x,y|dm,1),(R,y,x|dm,1),(Z,X[u]|X[v],m^(X[u]|X[v]),1),(Z,X[u],m^X[u],1),(Z,X[v],m^X[v],1),(Z,X[a],m^X[a],2),(Z,X[b],m^X[b],2),(Z,0,m,2)]
 f=fd/(key.replace(' ','_')+f'_{u}_{v}.json')
 if not f.exists():return'pending'
 g=json.loads(f.read_text());w=[(E[i],F(q))for i,q in g['w']];den=lcm(*(v.denominator for e,v in w));l=[(e,int(den*v))for e,v in w];qs=[]
 for V,must,drop,n0 in rr:
  cap=[sum(v for(i,j),v in l if r>>i&c>>j&1 and not(drop>>j&1))for r,c in V if c&must==must and c&~drop];qs.append(n0*max(cap)if cap else None)
 if g['status']=='strict':assert sum(x for e,x in l)>sum(qs)
 if g['status']=='none':assert None in qs
 return g['status']
def run(partial):
 T=threes()if partial else expand();G0=[tuple(g[32+i]for i in range(30))for g in G];ds=get();fs=json.loads((h/('nine_five_orphan_boxes.json'if partial else'nine_five_k24_d3_boxes.json')).read_text());old=json.loads((h/'nine_five_orphan_base_boxes.json').read_text())if partial else {};cc=Counter();ct=Counter();fd=h/('nine_five_orphan_quota'if partial else'nine_five_k24_d3_quota')
 for d,n in ds:
  D=tuple(d);dm=set(D);GS=[g for g in G0 if set(g[j]for j in D)==dm];f=signface(D,True);C,L,x=prepare(D);wi=[p for p in T if not(dm&{j for a in p for j in a})];R=set(wi);roots0=[]
  while R:
   p=next(iter(R));orb={tuple(sorted((g[i],g[j])for i,j in p))for g in GS}
   if not partial:orb={min(p,tuple(sorted((j,i)for i,j in p)))for p in orb}
   assert orb<=R;R-=orb;roots0.append(min(orb))
  qq=[]
  for p in roots0:
   a,b=zip(*p);tag=' '.join(map(str,[*D,*(j for v in p for j in v)]));bf=f(zero(a))&f(zero(b))
   for e in p:bf&={-v for v in f(zero(e))}
   if not bf:
    assert tag not in (old if partial else fs);cc['face']+=1;continue
   if partial:
    stabil=[g for g in GS if tuple(sorted((g[i],g[j])for i,j in p))==p];oo=set(range(30))-dm-set(a)-set(b);oo={i for i in oo if f(zero([*a,i]))&bf};oo={min(g[i]for g in stabil)for i in oo}
    if not oo:assert tag not in old;cc['empty orphan']+=1;continue
    s=cbox(old[tag],C,L,T[p]);cc['base '+s]+=1
    if s!='open':continue
    for i in sorted(oo):
     target=tuple((O if B[i]>>j&1 else z)for j,z in enumerate(T[p][:32]))+T[p][32:];k=tag+' '+str(i);st=cbox(fs[k],C,L,target);cc['orphan '+st]+=1
     if st=='open':qq.append((k,(*p,(i,)),(*a,i),b))
   else:
    s=cbox(fs[tag],C,L,T[p]);cc[s]+=1
    if s=='open':qq.append((tag,p,a,b))
  for key,p,a,b in qq:
   for u,v in combinations(range(4),2):ct[rawroles(D,p,a,b,u,v,fd,key)]+=1
  print('independent 3-defect native re-enumeration',partial,D,len(roots0),'real totals',cc,'role totals',ct,flush=True)
 print('PASS genuinely three native defects all real mark classes, complete alternate coordinate-ray quotas',partial,cc,ct,flush=True)
if __name__=='__main__':run('--orphan'in sys.argv)
