"""Coordinatized transferable joint capacities: for e=(i,j), a lower bound on outside share equals the minimum, over basic Γ0 fills, of the sum of its e-entries of atoms *not* marked-available (independently relaxed by column). Dyadic downward rounding is checked in exact field arithmetic for every atom before using only integers. For private outside pairs the resulting positive quota product cannot exceed the corresponding original cross-slack product."""
from polar_rankone_four_line import pre,ref,S,O,h,prlist,add,sub,mul,div,sign,fl
from polar_rankone_four_line_cones import calc
from polar_ranktwo_two_choices import gen
from itertools import combinations
from fractions import Fraction as Q
from functools import lru_cache,reduce
from operator import or_
import numpy as np,json,subprocess,sys,os,gzip,tempfile
from pathlib import Path

def main(v,ip,i0):
 D=(0,v);Q0=2048;_,_,M,R=pre([]);X=json.loads((h/'polar_balanced_basic_fills.json').read_text());x=json.loads((h/f'polar_ranktwo2_numeric_0_{v}.json').read_text());E=list(map(tuple,x['E']));P=next(u for u in x['profiles']if u['ip']==ip);old=int(P['old'][i0]);B=[R[k]for k in ref(list(zip(*R)))[0]];pr=prlist(D)[ip];from polar_ranktwo_three_forest import components
 ((d,p),)=components(D,pr);Y=calc(d,ip,p,B)['face_tuples'];ei={a:1<<k for k,a in enumerate(E)}
 @lru_cache(None)
 def rect(r,c):return sum(b for (i,j),b in ei.items()if r>>i&c>>j&1)
 sh=[t for f,t in Y if not(reduce(or_,(rect(r,c)for r,c in t),0)&~old)];assert sh;lo=np.full((30,32),Q0,dtype=np.int32)
 @lru_cache(None)
 def floor(t):
  if os.environ.get('ICO_QCHECK'):
   a,b=0,Q0+1
   while b>a+1:
    m=(a+b)//2
    if sign(sub(t,(Q(m,Q0),0)))>=0:a=m
    else:b=m
   return a
  a=int(fl(t)*Q0);q=(Q(a,Q0),0);assert sign(t)>=0
  while sign(sub(t,(Q(a+1,Q0),0)))>=0:a+=1
  while sign(sub(t,(Q(a,Q0),0)))<0:a-=1
  assert 0<=a<=Q0;return a
 for j in range(32):
  if j in D:continue
  C=X['columns'][j];L=C['rays'];F=C['fills'];val=np.zeros((len(F),len(L),30),dtype=np.int32);idx={k:b for b,k in enumerate(L)}
  for k,f in enumerate(F):
   for t,a,b in f:
    la=(Q(a),Q(b));
    for i in range(30):
     if R[t][i]!=O:val[k,idx[t],i]=floor(div(mul(la,R[t][i]),S[i][j]))
  opts=set()
  for T in sh:
   mask=0
   for r,c in T:
    if c>>j&1:mask|=sum(1<<k for k,t in enumerate(L)if not(M[t]&~r))
   opts.add(mask)
  for mask in opts:
   a=sum((val[:,k,:]for k in range(len(L))if not(mask>>k&1)),np.zeros((len(F),30),dtype=np.int32));lo[:,j]=np.minimum(lo[:,j],a.min(0));
 mand=[(i,j)for i,j in E if lo[i,j]>0];truthind=next(z for z in P['for_old'][i0]);full=int(truthind);truth=[e for i,e in enumerate(E)if not(full>>i&1)];assert set(mand)<=set(truth);B=len(truth);q=8;vs={};cl=[]
 def V(*p):
  if p not in vs:vs[p]=len(vs)+1
  return vs[p]
 def add(*p):cl.append(p)
 for l in range(q):
  for i in range(30):
   for j in range(32):
    if S[i][j]==O:add(-V('x',l,i),-V('y',l,j))
  for i in range(30):add(V('x',l,i),*(V('y',l,j)for j in range(32)if S[i][j]==O))
  for j in range(32):add(V('y',l,j),*(V('x',l,i)for i in range(30)if S[i][j]==O))
 Z=[];prv=[]
 for t,(i,j)in enumerate(truth):
  z=[V('z',t,l)for l in range(q)];p=[V('p',t,l)for l in range(q)];Z.append(z);prv.append(p);add(*z)
  for l in range(q):
   a,b=V('x',l,i),V('y',l,j);add(-z[l],a);add(-z[l],b);add(z[l],-a,-b);add(p[l],-z[l],*(z[g]for g in range(q)if g!=l))
 # Name an eight-outside clique before write; every support enlarged to a maximal rectangle still preserves any NEW private lower.
 ed=[[s for s,(a,b)in enumerate(truth[:m])if S[i][b]==O or S[a][j]==O]for m,(i,j)in enumerate(truth)];st=str(B)+'\n'+'\n'.join(' '.join(map(str,[i,len(y),*y]))for i,y in enumerate(ed));rs=subprocess.run(['/tmp/ico_gfool2','9','1000000'],input=st,text=True,capture_output=True,check=True).stdout.split();anc=[int(t)for t in rs[3:]]
 for l,t in enumerate(anc):i,j=truth[t];add(V('x',l,i));add(V('y',l,j))
 for l in range(len(anc),q-1):
  prev=[]
  for i in range(30):
   a,b=V('x',l,i),V('x',l+1,i);add(*prev,-a,b);v0=V('lex',l,i);add(*prev,-a,-b,v0);add(*prev,a,b,v0);prev=[-v0]
 Fd=0
 def lower(i,j):return mul((Q(int(lo[i,j]),Q0),0),S[i][j]);
 lv=[lower(i,j)for i,j in truth]
 for t,(i,j)in enumerate(truth):
  for s,(a,b)in enumerate(truth[:t]):
   if i==a or j==b or S[i][b]==O or S[a][j]==O:continue
   if sign(sub(mul(lv[t],lv[s]),mul(S[i][b],S[a][j])))>0:
    Fd+=1
    for l in range(q):add(-prv[t][l],-prv[s][l])
 tag=f'polar_valquota_{v}_{ip}_{i0}';print('new case',tag,'tree chambers',len(sh),'mandatory',B,'positive verified dyadic',len(mand),'positive private-pair incompatibilities a priori',Fd,'clauses',len(cl),'anch',len(anc),flush=True)
 cs=f'p cnf {len(vs)} {len(cl)}\n'+''.join(' '.join(map(str,a))+' 0\n'for a in cl)
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);cn=t/'s';cn.write_text(cs);pp=t/'d';
  if os.environ.get('ICO_QCHECK'):
   pp.write_bytes(gzip.decompress((h/(tag+'.gz')).read_bytes()));v=subprocess.run(['/tmp/ico_drattrim',cn,pp],text=True,capture_output=True,check=True).stdout;assert 's VERIFIED'in v;print(v[v.index('c detected empty'):].strip(),flush=True);print('PASS exact binary-search dyadic quota records and regenerated private-pair DRAT',flush=True);return
  r=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t','300',cn,pp],capture_output=True);print('solver code',r.returncode,flush=True)
  if r.returncode==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pp],text=True,capture_output=True);assert 's VERIFIED'in rr.stdout;(h/(tag+'.gz')).write_bytes(gzip.compress(pp.read_bytes(),5));print('PASS outside dyadically certified true private capacities and DRAT',flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
