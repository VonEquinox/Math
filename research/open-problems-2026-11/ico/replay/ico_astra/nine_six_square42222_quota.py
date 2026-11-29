"""Precise doubled-label quotas for all three actual failure counts of the 4+2+2+2+2 layer. Never infer the orientation of a native mark whose partner is not among the chosen genuine points: allow either symbol independently. Same axis paired genuine chords are globally near/far oriented by the real pole (or direction at infinity)."""
from nine_six_triangle_roles import cat,H,menu,h,O,weight,audit,F
from itertools import combinations,product
from functools import lru_cache
import json,sys,collections
it=iter((h/'eight_all_external_poles.dat').open());N,_=map(int,next(it).split());P=[list(map(int,next(it).split()))for _ in range(N)];C=collections.defaultdict(set)
for i,z in enumerate(P):
 for j,k in enumerate(z[5:]):
  if 0<=j<k:C[j,k].add(i)
def infos(s,a,b,f):
 case=1 if f>=0 else 0 if len(s)==4 else 2
 D=H([*s,*[j for e in (*a,*b)for j in e],*([f]if f>=0 else[])])
 LA=H([*s,*[j for e in a for j in e]]);LB=H([*s,*[j for e in b for j in e],*([f]if f>=0 else[])])
 roles=[]
 for ds,own,hasF in ((a,LA,False),(b,LB,f>=0)):
  J=set.intersection(*(C[tuple(d)]for d in ds));sels={}
  for pi in J:
   z=P[pi];m=z[5:];E=[(i,m[i])for i in s if i<m[i]and m[i]in s]
   if len(E)!=(2 if len(s)==4 else 1):continue
   # Ignore all not-genuine comparison partners, even for the (f,s) events; enumerate their symbol(s) independently. Two full chords are oriented by true projective group law; one representative for simultaneous relabelling of the two source copies is enough.
   H0=H([j for d in (*ds,*E)for j in d]);near=z[3]&H0;far=z[4]&H0;assert near|far==H0 and near&far==0 and all((near>>i&1)!=(near>>j&1)for i,j in (*ds,*E));free=own^H0
   for x in range(30):
    if not(free>>x&1):continue
   sub=free
   while True:
    left=near|sub;right=own^left
    pair=tuple(sorted((left,right)));sels.setdefault(pi,set()).add(pair)
    if not sub:break
    sub=(sub-1)&free
  roles.append(sels)
 valid=set()
 for ia,ra in roles[0].items():
  for ib,rb in roles[1].items():
   # A complete square needs distinct opposite matched partitions; a corner needs distinct remaining edges.
   if ia==ib:continue
   depa={tuple(sorted((i,P[ia][5+i])))for i in s if P[ia][5+i]in s};depb={tuple(sorted((i,P[ib][5+i])))for i in s if P[ib][5+i]in s}
   if depa&depb:continue
   valid.update((x,y)for x in ra for y in rb)
 return D,LA,LB,sorted(valid)
def dd(m):return cat(tuple(j for j in range(30)if m>>j&1))
def quotas(row,legs):
 s,aa,bb,f=row;D,A,B,t=infos(s,aa,bb,f);S=H(s);a,b=legs;g=[]
 for allowed,pair in ((A,a),(B,b)):
  for own in pair:g.append(menu(dd(D^allowed),own,D^own))
 if not all(g):return g
 g.append(menu(dd(D^S),S,D^S))
 if not g[-1]:return g
 return g+[menu(dd(D),0,S)]
def run(k,n,onlymark=False):
 rows=[]
 for j in range(3):rows+=[(j,ix,t)for ix,t in enumerate(json.loads((O/f'square42222_native{j}.json').read_text()))]
 fd=O/'square42222_quota';fd.mkdir(exist_ok=True);K0=collections.Counter();M=[1,1,1,1,1,6];repeat=0
 for ri,(case,i,row)in enumerate(rows):
  if ri%n!=k:continue
  _,_,_,options=infos(*row);assert options;configs=[];ok=0
  for j,t in enumerate(options):
   fp=fd/f'{case}_{i}_{j}.json';G=quotas(row,t)
   if fp.exists():
    z=json.loads(fp.read_text());assert z['row']==row and z['t']==list(map(list,t));st=z['st'];w=[(a,F(q))for a,q in z['w']]
   elif not all(G):st='none';w=[]
   elif onlymark:st='unknown';w=[]
   else:w,st=weight(G,M)
   if st=='strict':
    a,b,q=audit(G,M,w);assert a>b
   elif st=='none':assert not all(G)
   if not fp.exists()and st!='unknown':fp.write_text(json.dumps(dict(row=row,t=t,st=st,w=[(a,str(q))for a,q in w]),separators=(',',':'))+'\n')
   K0[st]+=1;ok+=(st in('unknown','open'));configs.append(st)
  print('marked',case,i,'orientations',len(options),'possible',ok,'statuses',','.join(configs),flush=True);repeat+=1
 print('PASS all marked native square-two-type strict/empty menus rechecked, counts labelled cases',repeat,'all quotas',K0,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:3]),'--mark'in sys.argv)
