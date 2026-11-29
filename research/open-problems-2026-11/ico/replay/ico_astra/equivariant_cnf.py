"""Necessary refined covers invariant under one specified isometry, with exact label permutation orbits."""
from refined_cnf import *
from reflection_search import G,vs,F,fs,vi,fi,P as REFL
from construct_ico import neg

def groupelt(name):
 inv=tuple(fi[tuple(sorted(vi[tuple(neg(z) for z in vs[j])] for j in f))] for f in fs)+tuple(vi[tuple(neg(z) for z in v)] for v in vs)
 def powr(g,m):
  h=tuple(range(32))+tuple(range(30))
  for _ in range(m):h=tuple(g[t+32*(i>=32)] for i,t in enumerate(h))
  return h
 ID=powr(inv,0);identity=tuple(range(30))
 if name=='central':return inv,2
 if name=='mirror':return min(g for g,x,y in REFL),2
 # Distinguish rotations by determinant sign via parity in H3 Coxeter words.
 pos={ID};todo=[ID];rs=[(g,k) for g,x,y in REFL for k,z,w in REFL]
 two=[tuple(g[t+32*(i>=32)] for i,t in enumerate(k)) for g,k in rs]
 while todo:
  h=todo.pop()
  for g in two:
   v=tuple(g[t+32*(i>=32)] for i,t in enumerate(h))
   if v not in pos:pos.add(v);todo.append(v)
 assert len(pos)==60
 order=int(name.split('_')[-1]);return min(g for g in pos if g!=ID and powr(g,order)==ID),order

def mulperm(g,ell,n):return tuple(g[t] for t in ell)

def make(name,s,out,half=True,rb=11):
 S=load(False);n,m=32,30;g,p=groupelt(name);R,C=g[:32],g[32:];k=rb; fixed=k-s*p;assert fixed>=0
 lab=range(k);sigma=[i-i%p+(i+1)%p for i in range(s*p)]+list(range(s*p,k));special=[tuple(range(i*p,(i+1)*p)) for i in range(s)]
 orderpairs=[(w[0],u) for w in special for u in w[1:]]+[(j*p,(j+1)*p) for j in range(s-1)]+[(i,i+1) for i in range(s*p,k-1)];assert len(set(orderpairs))==len(orderpairs)
 N={};cl=[];cache={};
 def vi(q):
  if q not in N:N[q]=len(N)+1
  return N[q]
 def act(q):
  v,*z=q;l=z[-1];z[-1]=sigma[l]
  if v in ('r','z','t'):z[0]=R[z[0]]
  if v in ('c',):z[0]=C[z[0]]
  if v in ('z','t'):z[1]=C[z[1]]
  return (v,*z)
 def var(*q):
  if q not in cache:
   orb={q};w=act(q)
   while w not in orb:orb.add(w);w=act(w)
   i=vi(min(orb));cache.update((u,i) for u in orb)
  return cache[q]
 def add(*args):
  d=sorted(set(args));
  if not any(-v in d for v in d):cl.append(tuple(d))
 P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O];D={(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v==O};diff=0
 for i,j in D:
  for l in lab:add(-var('r',i,l),-var('c',j,l))
 for i,j in P:
  zz=[var('z',i,j,l) for l in lab];add(*zz)
  for l in lab:
   a=var('r',i,l);b=var('c',j,l);z=zz[l];t=var('t',i,j,l);add(-a,-b,z);add(-z,a);add(-z,b);add(-t,z);add(t,-z,*(zz[h] for h in lab if h!=l));
   for h in lab:
    if h!=l:add(-t,-zz[h])
 for (i,j),(h,q) in combinations(P,2):
  if i==h or j==q or (i,q) in D or (h,j) in D:continue
  if sign(sub(mul(S[i][j],S[h][q]),mul(S[i][q],S[h][j])))<=0:continue
  # select only lex-first positive pair in symmetry orbit (directed by sorted endpoints)
  e=tuple(sorted(((i,j),(h,q))));v=tuple(sorted(((R[i],C[j]),(R[h],C[q]))));
  while v>e:v=tuple(sorted((R[x],C[y]) for x,y in v))
  if v!=e:continue
  diff+=1
  for l in lab:add(-var('t',i,j,l),-var('t',h,q,l))
 for l in lab:
  if k==11:add(*(var('t',i,j,l) for i,j in P)) # global RCB=11, hence all maximal inflated selection minimal
  for i in range(n):add(var('r',i,l),*(var('c',j,l) for j in range(m) if (i,j) in D))
  for j in range(m):add(var('c',j,l),*(var('r',i,l) for i in range(n) if (i,j) in D))
 for a,b in orderpairs:
  prev=None
  for i in range(n):
   ra,rb=var('r',i,a),var('r',i,b);pred=[] if prev is None else [-prev];add(*pred,-ra,rb)
   if i<n-1:
    w=vi(('cmp',a,b,i));add(*pred,-ra,-rb,w);add(*pred,ra,rb,w);prev=w
 if half:
  from reflection_search import Gtab,action
  B,C=393967375,72931325;imgs=sorted({(action(ar,B),action(ac,C)) for ar,ac in Gtab});assert len(imgs)==30
  for u,(B,C) in enumerate(imgs):
   for l in lab:
    h=vi(('half',u,l));add(-h,*(var('r',i,l) for i in range(n) if B>>i&1));add(-h,*(var('c',j,l) for j in range(m) if C>>j&1))
   for zz in combinations(lab,k-9):add(*(vi(('half',u,z)) for z in zz))
 cl=sorted(set(cl));hh=hashlib.sha256();
 with open(out,'wb') as f:
  q=f'p cnf {len(N)} {len(cl)}\n'.encode();f.write(q);hh.update(q)
  for c in cl:q=(' '.join(map(str,c))+' 0\n').encode();f.write(q);hh.update(q)
 print(name,p,s,k,fixed,len(N),len(cl),hh.hexdigest(),flush=True)
 return N,cache
if __name__=='__main__':
 a=ArgumentParser();a.add_argument('name');a.add_argument('cycles',type=int);a.add_argument('out');a.add_argument('--no-half',action='store_true');a.add_argument('--width',type=int,default=11);t=a.parse_args();make(t.name,t.cycles,t.out,not t.no_half,t.width)
