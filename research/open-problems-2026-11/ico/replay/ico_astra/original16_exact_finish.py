"""Independent exact metric reconstruction of every surviving labelled contact pattern. Modular zero is treated as a wildcard, not as impossible. A genuine all-sides-positive 16-vertex candidate gives an affine 4D witness; absence must be certified by exhausting every recorded modular leaf."""
from pathlib import Path
from original_balanced_real import ref,ker
from polar_threelevel_pencils import Q,O,ONE,sign,div,mul,sub,add,neg,sumq
from nine_four_split_stress import group,h
from construct_ico import build
from functools import lru_cache
from collections import Counter,defaultdict
import json,sys
P0,fac=build();P=[tuple((Q(a),Q(b))for a,b in x)+(ONE,)for x in P0];E=[tuple(neg(t)for t in n)+(b,)for n,b,r in fac.values()];ZERO=(O,)*4
def plus(x,y):return tuple(map(add,x,y))
def minus(x,y):return tuple(map(sub,x,y))
def scale(a,x):return tuple(mul(a,y)for y in x)
@lru_cache(None)
def ray(d,x,y):
 for i in range(3):
  if P[x][i]!=P[y][i]:break
 else:raise AssertionError()
 v=div(sub(d[i],mul(d[3],P[x][i])),sub(P[x][i],P[y][i]));u=add(v,d[3]);z=scale(u,P[x])
 if minus(z,scale(v,P[y]))!=d:return None,'chord-equation'
 if min(sign(t)for t in (u,v))<=0:return None,'nonpositive-chord'
 return z,None
@lru_cache(None)
def val(w):
 if sign(w[3])<=0:return False
 return all(sign(sumq(mul(a,b)for a,b in zip(r,w)))>=0 for r in E)
def st(A,B):
 cols=[[x,y,neg(z),r]for x,y,z,r in zip(P[B[0]],P[A[1]],P[B[1]],P[A[0]])];piv,y=ref(cols);assert piv==[0,1,2];beta=y[0][-1];D=minus(scale(beta,P[B[0]]),P[A[0]]);W=[]
 for a,b in zip(A,B):
  z,err=ray(D,b,a);assert not err;W.append(minus(z,D))
 return [[ZERO,D],W]
def exact(M,steps,explicit=False):
 A=tuple(r for r in M[0][:4]);B=tuple(r for r in M[1][:4]);X=st(A,B)
 for s,mask in steps:
  u=len(X[s]);y=X[1-s];K=[j for j in range(len(y))if mask>>j&1]
  def label(j):return M[j][u]if s else M[u][j]
  i,j=K[:2];z,err=ray(minus(y[i],y[j]),label(i),label(j))
  if err:return err,None
  w=minus(z,y[i]);X[s].append(w)
  for v,t in enumerate(y):
   r=plus(t,w)
   if v in K and (sign(r[3])<=0 or r!=scale(r[3],P[label(v)])):return 'further-native-ray',None
   if not val(r):return 'outside-true-section',None
 return 'YES',X
def enc(v):return [[str(a),str(b)]for a,b in v]
def export(X,M):
 u,v=X;a=max((neg(t[3])for t in u),key=lambda k:Qkey(k));b=min((t[3]for t in v),key=lambda k:Qkey(k));c=div(add(a,b),(Q(2),Q(0)));w=[O,O,O,c];nu=[plus(t,w)for t in u];nv=[minus(t,w)for t in v];out=[]
 for side,ls in ((1,nu),(-1,nv)):
  for t in ls:
   assert sign(t[3])>0;out.append(tuple(div(s,t[3])for s in t[:3])+(div((Q(side),Q(0)),t[3]),))
 covered={i for row in M for i in row if i>=0};out.extend(P[j][:3]+(O,)for j in range(30)if j not in covered);assert len(out)==16
 (h/'original16_true_coordinates.json').write_text(json.dumps(dict(vertices=list(map(enc,out)),marks=M))+'\n')
from functools import cmp_to_key
Qkey=cmp_to_key(lambda a,b:sign(sub(a,b)))
def run(f,expected):
 g=group();pg=[list(map(int,l.split()))for l in(h/'original16_native_programs.dat').open()];gr=[list(map(int,l.split()))for l in(h/'original16_native_adj.dat').open()];lookup={tuple((int(x)+118*int(y))%251 for x,y in p):j for j,p in enumerate(P)};assert len(lookup)==30
 H=Counter();labels=defaultdict(dict);lit=Counter();n=0
 for l in f.open():
  k,seq,rr,cc,*v=map(int,l.split());nr,nc,*cm=gr[k][1:];assert len(cm)==nc and (nr,nc)==(rr,cc),'a partial two-neighbor closure needs separate true reconstruction';R=[v[8+4*i:12+4*i]for i in range(rr)];b=8+4*rr;C=[v[b+4*j:b+4*j+4]for j in range(cc)];M=[[-1]*cc for i in range(rr)]
  for i in range(rr):
   for j in range(cc):
    if cm[j]>>i&1:
     w=tuple((a+b)%251 for a,b in zip(R[i],C[j]));assert w[3]!=0,'modular zero must remain a wildcard';t=pow(w[3],-1,251);M[i][j]=lookup[tuple(a*t%251 for a in w)]
  d=[j for r in M for j in r if j>=0];assert len(d)==len(set(d))and len(d)==30-(16-rr-cc);assert [(M[0][j],M[1][j])for j in range(4)]==list(zip(v[:8:2],v[1:8:2]))
  can=min(tuple(p[j]for j in d)for p in g);labels[k].setdefault(can,M);lit[k]+=1;n+=1
 assert n==expected,(n,expected);print('complete mod outputs',n,'distinct labelled native matrices up to physical H3 only',sum(map(len,labels.values())),'by chart',[(k,lit[k],len(z))for k,z in sorted(labels.items())],flush=True)
 for k,D in sorted(labels.items()):
  p,q,s,*v=pg[k][1:];steps=list(zip(v[::2],v[1::2]));assert len(steps)==s;rows=Counter()
  for idx,M in enumerate(D.values()):
   z,X=exact(M,steps);rows[z]+=1;H[z]+=1
   if X is not None:
    export(X,M);print('TRUE physical original16',k,idx,flush=True);return True
  print('exact physical label cases graph',k,dict(rows),flush=True)
 print('PASS complete actual signed golden reconstruction final rejection hist',dict(H),'no genuine 16-vertex four-dimensional outer.',flush=True);return False
if __name__=='__main__':run(h/(sys.argv[1]if len(sys.argv)>1 else'original16_modular_all.dat'),int(sys.argv[2])if len(sys.argv)>2 else 4400)
