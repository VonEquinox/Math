"""Asymmetric completions of any t distinct maximal rectangles from the geometric 12-label catalogue.
Completeness for the selected subfamilies, not for all possible 11-label supports.
"""
from check_symmetry_controls import explicit
from refined_cnf import *
from reflection_search import Gtab,action
import subprocess as sp,gzip,shutil,os
S=load(False);D=[(i,j) for i,r in enumerate(S) for j,x in enumerate(r) if x==O];E=[(i,j) for i,r in enumerate(S) for j,x in enumerate(r) if x!=O];ix={e:x for x,e in enumerate(E)}
cat=explicit();gm=[tuple(cat.index((action(g,a),action(h,b))) for a,b in cat) for g,h in Gtab];assert len(set(gm))==120
rest=[sum(1<<l for l,(a,b) in enumerate(cat) if a>>i&1 and b>>j&1) for i,j in E]
strict=[];compat=[]
for x,(i,j) in enumerate(E):
 mask=0
 for y,(h,v) in enumerate(E):
  if S[i][v]==O or S[h][j]==O:mask|=1<<y
  elif y>x and sign(sub(mul(S[i][j],S[h][v]),mul(S[i][v],S[h][j])))>0:strict.append((x,y))
 compat.append(mask)

def orbits(t):
 R=set(combinations(range(12),t));r=[]
 while R:
  x=min(R);o={tuple(sorted(g[i] for i in x)) for g in gm};R-=o;r.append((x,len(o)))
 assert sum(n for x,n in r)==len(list(combinations(range(12),t)));return r

def anchors(no,k):
 # Search deterministic maximum-(capped k+1) disjoint conflict clique on *original* support.
 best=[];nodes=0
 def dfs(mask,q):
  nonlocal best,nodes
  nodes+=1
  if len(q)>len(best):best=q[:]
  if len(best)>k or nodes>100000:return
  seq=[];colors=[];t=0;remain=mask
  while remain:
   t+=1;m=remain
   while m:
    bit=m&-m;x=bit.bit_length()-1;m^=bit;remain^=bit;m&=~compat[x];seq.append(x);colors.append(t)
  for l in reversed(range(len(seq))):
   if len(q)+colors[l]<=len(best) or len(best)>k or nodes>100000:return
   x=seq[l];dfs(mask&compat[x],q+[x]);mask^=1<<x
 dfs(sum(1<<x for x in no),[]);assert all(compat[x]>>y&1 for x,y in combinations(best,2));return best

def make(c,u=11):
 k=u-len(c);m=sum(1<<l for l in c);M=[z&m for z in rest];no=[x for x,h in enumerate(M) if not h];anc=anchors(no,k);F=[];N={};single=[];double=[];used=set(no)
 if len(anc)>k:return None,anc,None,None,None
 for x,y in strict:
  v=M[x]|M[y];sz=v.bit_count()
  if sz>=2:continue
  if sz==0:double.append((x,y))
  elif M[x] and M[y]:single.append((x,y));used.update((x,y))
 # If only one endpoint has a fixed hit, the uncovered endpoint's coverage already provides a distinct label in the union.
 def var(key):
  if key not in N:N[key]=len(N)+1
  return N[key]
 def a(i,l):return var(('r',i,l))
 def b(j,l):return var(('c',j,l))
 def z(x,l):return var(('z',x,l))
 for l in range(k):
  for i in range(32):a(i,l)
  for j in range(30):b(j,l)
  for i,j in D:F.append((-a(i,l),-b(j,l)))
  # Maximality safe under inflation for all these covering conditions.
  for i in range(32):F.append((a(i,l),*(b(j,l) for y,j in D if y==i)))
  for j in range(30):F.append((b(j,l),*(a(i,l) for i,y in D if y==j)))
 for x in sorted(used):
  i,j=E[x]
  for l in range(k):
   v=z(x,l);aa=a(i,l);bb=b(j,l);F.extend(((-aa,-bb,v),(-v,aa),(-v,bb)))
 for x in no:F.append(tuple(z(x,l) for l in range(k)))
 for x,y in single:F.append(tuple(v for l in range(k) for v in (z(x,l),z(y,l))))
 for x,y in double:
  for l in range(k):F.append(tuple(v for q in range(k) if q!=l for v in (z(x,q),z(y,q))))
 for l,x in enumerate(anc):F.append((z(x,l),))
 # Free labels not anchored are ordered by row mask. Auxiliary prefix setting only forces equality, suffices.
 for l in range(len(anc),k-1):
  prev=()
  for i in range(32):
   A,B=a(i,l),a(i,l+1);F.append((*prev,-A,B))
   if i<31:
    v=var(('lex',i,l));F.extend(((*prev,-A,-B,v),(*prev,A,B,v)));prev=(-v,)
 return (N,F),anc,no,single,double

def run(t,j,secs,repeat=False,u=11):
 data=here/'near_catalogue';data.mkdir(exist_ok=True);c,sz=orbits(t)[j];key=f'w{u}_t{t}_o{j}';res=data/(key+'.json')
 if res.exists() and not repeat:
  h=json.loads(res.read_text())
  if h['status'] not in ('timeout',):print('existing',key,h['status']);return
 pack,anc,no,pairs,both=make(c,u);info=dict(t=t,target=u,orbit=j,multiplicity=sz,fixed=list(c),anchor=[E[x] for x in anc])
 if pack is None:
  info['status']='excluded_fooling';res.write_text(json.dumps(info)+'\n');print('RESULT',key,info['status'],len(anc),flush=True);return
 N,F=pack;tmp=Path('/tmp')/('ico_near_'+key);cnf=Path(str(tmp)+'.cnf');drat=Path(str(tmp)+'.drat')
 with cnf.open('w') as f:
  f.write(f'p cnf {len(N)} {len(F)}\n');f.writelines(' '.join(map(str,v))+' 0\n' for v in F)
 info.update(vars=len(N),clauses=len(F),uncovered=len(no),single_pairs=len(pairs),double_pairs=len(both),sha256=hashlib.sha256(cnf.read_bytes()).hexdigest())
 sol=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';proc=sp.run([str(sol),'--modelalllits','-t',str(secs),str(cnf),str(drat)],capture_output=True)
 if proc.returncode==20:
  ver=sp.run(['/tmp/drat-trim',str(cnf),str(drat)],capture_output=True);assert b's VERIFIED' in ver.stdout;(data/(key+'.verify')).write_bytes(ver.stdout);info['status']='excluded_drat'
  with drat.open('rb') as a,gzip.open(str(data/(key+'.drat.gz')),'wb',compresslevel=6) as b:shutil.copyfileobj(a,b)
 elif proc.returncode==10:
  pp={int(v) for r in proc.stdout.decode().splitlines() if r.startswith('v ') for v in r[2:].split() if int(v)>0};k=u-t
  rect=[cat[x] for x in c]+[(sum(1<<i for i in range(32) if N['r',i,l] in pp),sum(1<<j for j in range(30) if N['c',j,l] in pp)) for l in range(k)]
  assert all(not(a>>i&1 and b>>j&1) for a,b in rect for i,j in D);cov=[sum(1<<l for l,(a,b) in enumerate(rect) if a>>i&1 and b>>j&1) for i,j in E];assert all(cov);assert all((cov[x]|cov[y]).bit_count()>=2 for x,y in strict);info['status']='refined_cover';info['rectangles']=rect
 else:info['status']='timeout'
 res.write_text(json.dumps(info)+'\n');cnf.unlink(missing_ok=True);drat.unlink(missing_ok=True);print('RESULT',key,info['status'],'anchors',len(anc),'clauses',len(F),flush=True)

if __name__=='__main__':
 p=ArgumentParser();p.add_argument('t',type=int);p.add_argument('--orbit',type=int);p.add_argument('--secs',type=int,default=30);p.add_argument('--target',type=int,default=11);p.add_argument('--summary',action='store_true');p.add_argument('--repeat',action='store_true');arg=p.parse_args()
 if arg.summary:print(orbits(arg.t));exit()
 for j in range(len(orbits(arg.t))) if arg.orbit is None else [arg.orbit]:run(arg.t,j,arg.secs,arg.repeat,u=arg.target)
