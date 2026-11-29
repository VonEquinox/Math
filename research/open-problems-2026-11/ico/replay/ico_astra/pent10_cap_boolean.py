"""Independent scout for the entire one-extra-vertex cap, without any transverse oriented matroid enumeration. Assign to each of 31 true vertices a subset of ten generating slots, exactly seven triples and twenty-four quadruples. Each actual face is the exact trace of a source coordinate zero complex. Satisfiable proves ONLY that a support relaxation is consistent, never existence of geometry. An unverified UNSAT is not a theorem."""
from pathlib import Path
import sys,subprocess,tempfile,hashlib,json
from itertools import combinations
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];from facet_puncture_pent8 import targets5,fs
D=h/'pent10_h7n31'
def enc(code):
 fs0=dict(targets5())[code];Q=[];V=0
 def new():
  nonlocal V;V+=1;return V
 one=new();Q.append((one,))
 def add(*x):
  if one in x:return
  Q.append(tuple(k for k in x if k!=-one))
 def thes(l,n):
  a=[one]+[-one]*n
  for x in l:
   b=[one]
   for i in range(1,n+1):
    u,w=a[i],a[i-1]
    if w==-one:y=-one
    elif u==-one and w==one:y=x
    else:y=new();add(-u,y);add(-x,-w,y);add(-y,u,x);add(-y,u,w)
    b.append(y)
   a=b
  return a
 B=[[new()for j in range(10)]for i in range(31)];sh=[]
 for v,r in enumerate(B):
  t=thes(r,5);add(t[3]);add(-t[5]);sh.append(-t[4])
 t=thes(sh,8);add(t[7]);add(-t[8]);t=thes([sh[v]for v in (*fs[0],30)],2);add(-t[2])
 # Under global ten-label relabeling, choose the column vectors of B in descending lexicographic order; NO equality of physical vertex or facet parameters.
 for i in range(9):
  eq=one
  for row in B:
   x,y=row[i:i+2];add(-eq,x,-y);t=new();add(-t,eq);add(-t,-x,y);add(-t,x,-y);add(-eq,-x,-y,t);add(-eq,x,y,t);eq=t
 for face in fs0:
  A=[]
  for i in range(10):
   t=new();A.append(t);add(*[B[v][i]for v in face],t)
   for v in face:add(-t,-B[v][i])
  for v in range(31):
   if v in face:continue
   l=[]
   for i in range(10):
    t=new();l.append(t);add(-t,A[i]);add(-t,B[v][i])
   add(*l)
 return B,V,Q
def run(code,lim,rp):
 B,V,Q=enc(code);cd=h.parent/'ico_mining/external/Cadical/build/cadical'
 with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as td:
  p=Path(td);f=p/'q';dr=p/'proof';f.write_text(f'p cnf {V} {len(Q)}\n'+''.join(' '.join(map(str,q))+' 0\n'for q in Q));a=subprocess.run([cd,'-t',str(lim),f,*([dr]if rp else[])],capture_output=True);st='SAT'if a.returncode==10 else 'UNVERIFIED_UNSAT'if a.returncode==20 else 'OPEN'
  if a.returncode==10:
   tru={i for l in a.stdout.decode().splitlines()if l.startswith('v ')for i in map(int,l.split()[1:])if i>0};Z=[sum(1<<i for i in range(10)if row[i]in tru)for row in B];assert sum(z.bit_count()==3 for z in Z)==7 and len(set(Z))==31
   for F in dict(targets5())[code]:
    import functools,operator
    t=functools.reduce(operator.or_,(Z[v]for v in F),0);assert {v for v,s in enumerate(Z)if not(s&~t)}==set(F)
   (D/f'pure_boolean_cap{code}.json').write_text(json.dumps(Z)+'\n')
  if a.returncode==20 and rp:
   z=subprocess.run(['/tmp/ico_drattrim',f,dr,'-f'],capture_output=True);assert b'VERIFIED'in z.stdout;st='DRAT_VERIFIED'
  print('pure 31-vertex Boolean cap target',code,'vars',V,'clauses',len(Q),'sha256',hashlib.sha256(f.read_bytes()).hexdigest(),st,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
