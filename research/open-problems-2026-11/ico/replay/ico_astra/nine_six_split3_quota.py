"""All actual 4+2+2+1+1+1 with one pair on each doubled axis. Native three singleton points lie on neither double. Use shared residual sign with complete three-mark copy roles; then exact 1+1+1+1+1+6 genuine label capacity. No conjecture or orientation extension of an unknown outer."""
from nine_six_square42222_quota import P,C,menu,dd,H,O,weight,audit,F
from nine_shared_residual_gauge import ok
from itertools import product
from functools import lru_cache
import json,sys,collections
@lru_cache(None)
def orient(s,a,b):
 def options(e):
  Z=[]
  for i in C[e]:
   z=P[i];m=z[5:];es=frozenset((r,m[r])for r in s if r<m[r]and m[r]in s)
   if len(es)!=2:continue
   own=H((*s,*e));pp=(z[3]&own,z[4]&own);assert pp[0]|pp[1]==own and not(pp[0]&pp[1])and all(u.bit_count()==3 for u in pp);Z.append((es,tuple(sorted(pp)))); 
  return Z
 return sorted({(x,y)for ea,x in options(a)for eb,y in options(b)if not(ea&eb)})
from ten_seven_role_quota import cat as cat0
@lru_cache(maxsize=55)
def dd(m):return cat0.__wrapped__(tuple(i for i in range(30)if m>>i&1))
def run(k,n,stage):
 Z=json.loads((O/'square22split_native.json').read_text());md=O/'square22split_marks';md.mkdir(exist_ok=True);fd=O/'square22split_quota';fd.mkdir(exist_ok=True);M=[1,1,1,1,1,6];C=collections.Counter()
 for ix,row in enumerate(Z):
  if ix%n!=k:continue
  s,a,b,f=map(tuple,row);S,A,B,F0=map(H,(s,a,b,f));Q=S|A|B|F0;J=A|B|F0;opts=orient(s,a,b);assert opts
  if stage=='mark':
   ss=[t for t in opts if ok(B|F0,*t[0])and ok(A|F0,*t[1])];(md/f'{ix}.json').write_text(json.dumps(ss,separators=(',',':'))+'\n');C['ok'if ss else'gauge_none']+=1;continue
  fp0=md/f'{ix}.json'
  if not fp0.exists():continue
  ss=json.loads(fp0.read_text())
  for it,t in enumerate(ss):
   z=fd/f'{ix}_{it}.json'
   if stage=='resume' and z.exists():
    prev=json.loads(z.read_text());assert prev['t']==t and prev['row']==row;C[prev['st']]+=1;continue
   g=[menu(dd(B|F0),p,Q^p)for p in t[0]]+[menu(dd(A|F0),p,Q^p)for p in t[1]];assert all(g)
   g.append(menu(dd(J),S,A|B))
   if g[-1]:g.append(menu(dd(Q),0,S))
   if z.exists():j=json.loads(z.read_text());assert j['row']==row and j['t']==t;w=[(i,F(v))for i,v in j['w']];r=j['st']
   elif not all(g):w=[];r='none'
   else:w,r=weight(g,M)
   if r=='strict':de,ca,_=audit(g,M,w);assert de>ca
   elif r=='none':assert not all(g)
   if not z.exists():z.write_text(json.dumps(dict(row=row,t=t,st=r,w=[(i,str(v))for i,v in w]),separators=(',',':'))+'\n')
   C[r]+=1
  print('row',ix,'number assignments',len(ss),flush=True)
 print('PASS candidate audit stage',stage,'records',C,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
