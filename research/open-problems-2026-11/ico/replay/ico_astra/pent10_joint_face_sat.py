"""Independent simultaneous CNF over selected representatives and selected 31 true face traces. Five weak and 25 strong marks. No native graph labeling is presumed. An UNSAT return counts only after a separate DRAT check; SAT/timeout are openly retained in this auxiliary path, even if primary true-star enumeration has excluded the source."""
from pathlib import Path
import sys,inspect,itertools,subprocess,tempfile,hashlib,os
h=Path(__file__).resolve().parent;sys.path.insert(0,str(h));import original_joint_true_faces_sat as v
def encode(C):
 s=inspect.getsource(v.encode).replace('K=11','K=10').replace('len(tags)>=11','len(tags)>=6')
 s=s.replace('a=thresh([-vv[i]for i in tags],len(tags)-11+1);add(-a[-1])','''wk=[new()for i in range(N)];st=[]
 for i in range(N):
  add(-wk[i],vv[i])
  if i in tags:
   y=new();add(-y,vv[i]);add(-y,-wk[i]);add(-vv[i],wk[i],y);st.append(y)
 a=thresh(wk,6);add(a[5]);add(-a[6])
 a=thresh(st,6);add(a[6])''').replace("a=thresh([f for f,(s,m)in zip(F,M)if s==b and m>>i&1],3);add(-vv[i],a[2]);add(-vv[i],-a[3])","""a=thresh([f for f,(s,m)in zip(F,M)if s==b and m>>i&1],3);add(-vv[i],-a[3])
   if b==3:add(-vv[i],a[2])
   else:add(-vv[i],a[1]);add(-vv[i],wk[i],a[2]);add(-wk[i],-a[2])""")
 ns={};exec(s,v.__dict__,ns);return ns['encode'](C)
def run(folder,k,step,lim):
 D=h/folder
 while not (D/'shape_top.dat').exists():__import__('time').sleep(.5)
 T={int(t[0]):list(map(int,t[7:]))for l in(D/'shape_top.dat').open()if(t:=l.split())}
 log=D/f'jointSAT{k}.log';done={int(l.split()[1])for l in log.open()if l.rstrip().endswith('VERIFIED')}if log.exists()else set()
 with log.open('a')as f:
  for i in sorted(T,reverse=True):
   if i%step!=k or i in done:continue
   nv,cs=encode(T[i])
   with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as td:
    t=Path(td);a=t/'q';p=t/'proof';a.write_text(f'p cnf {nv} {len(cs)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in cs));dd=hashlib.sha256(a.read_bytes()).hexdigest();q=subprocess.run([v.cd,'-t',str(lim),a,p],capture_output=True)
    if q.returncode==20:
     w=subprocess.run([v.dr,a,p,'-f'],capture_output=True);assert b'VERIFIED'in w.stdout;st='VERIFIED'
    else:st='RELAXED' if q.returncode==10 else 'OPEN'
    print('SOURCE',i,len(T[i]),'sha256',dd,'clauses',len(cs),st,flush=True,file=f)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
