"""Pure binary necessary condition for each union of exact component-cover possibilities. Each component chooses ONE possible maximal envelope, and the q ordinary outside rank-one labels cover the rest; all supports are relaxed outside the two required targets. Cases may be explored with or without fixing the first component choice."""
from polar_ranktwo_bare_sat import S,O
from pathlib import Path
from itertools import combinations
import time,subprocess,sys,json,tempfile,gzip
h=Path(__file__).resolve().parent
def gen(E,gs,q,out):
 full=(1<<len(E))-1;only=[];anc=full
 for gg in gs:
  un=0;al=full
  for a in gg:un|=a;al&=a
  only.append(al);anc&=~un
 tar=[(k,e)for k,e in enumerate(E)if not any(a>>k&1 for a in only)];AE=[e for k,e in enumerate(E)if anc>>k&1];an=[]
 if AE:
  ed=[[b for b,(a,c)in enumerate(AE[:z])if S[a][j]==O or S[i][c]==O]for z,(i,j)in enumerate(AE)];data=str(len(AE))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(ed));zz=subprocess.run(['/tmp/ico_gfool2',str(q+1),'60000'],input=data,capture_output=True,text=True,check=True).stdout.split();an=[AE[int(a)]for a in zz[3:]]
 assert len(an)<=q
 vs={};L=[]
 def v(*a):
  if a not in vs:vs[a]=len(vs)+1
  return vs[a]
 def ap(*a):L.append(a)
 def amo(x,g):
  prv=0
  for i,c in enumerate(x):
   if prv:ap(-prv,-c)
   if i+1<len(x):
    y=v('amo',g,i);ap(-c,y)
    if prv:ap(-prv,y)
    prv=y
 V=[[v('group',g,i)for i in range(len(t))]for g,t in enumerate(gs)]
 for g,x in enumerate(V):ap(*x);amo(x,g)
 for l in range(q):
  for i in range(30):
   for j in range(32):
    if S[i][j]==O:ap(-v('x',l,i),-v('y',l,j))
  if l<len(an):i,j=an[l];ap(v('x',l,i));ap(v('y',l,j))
  for i in range(30):ap(v('x',l,i),*(v('y',l,j)for j in range(32)if S[i][j]==O))
  for j in range(32):ap(v('y',l,j),*(v('x',l,i)for i in range(30)if S[i][j]==O))
 for k,(i,j)in tar:
  xx=[v('z',k,l)for l in range(q)];opts=[V[g][f]for g,t in enumerate(gs)for f,a in enumerate(t)if a>>k&1];ap(*opts,*xx)
  for l,z in enumerate(xx):
   x=v('x',l,i);y=v('y',l,j);ap(-z,x);ap(-z,y);ap(z,-x,-y)
 for l in range(len(an),q-1):
  last=[]
  for i in range(30):
   u=v('x',l,i);w=v('x',l+1,i);ap(*last,-u,w);z=v('lex',l,i)
   if i<29:ap(*last,-u,-w,z);ap(*last,u,w,z);last=[-z]
 out.write_text('p cnf %d %d\n'%(len(vs),len(L))+''.join(' '.join(map(str,t))+' 0\n'for t in L));return len(L),len(an),len(AE)
def main(D,ix,it=-1,mod=1,lim=80):
 f=h/('polar_ranktwo2_scopes_'+'_'.join(map(str,D))+'.json')
 while not f.exists():time.sleep(1)
 X=json.loads(f.read_text());E=list(map(tuple,X['E']));pp=next(v for v in X['profiles']if v['ip']==ix);raw=[[int(a)for a in gg]for gg in pp['groups']];q=11-pp['s'];key='_'.join(map(str,D))+'_'+str(ix)
 with tempfile.TemporaryDirectory(prefix='g2two')as t:
  t=Path(t)
  for i in(range(it,len(raw[0]),mod)if it>=0 else[-1]):
   gs=([[raw[0][i]]]+raw[1:])if i>=0 else raw;cn=t/'a.cnf';p=t/'p';n,na,a0=gen(E,gs,q,cn);v=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t',str(lim),cn,p],capture_output=True)
   if v.returncode!=20:
    print('SUPPORT'if v.returncode==10 else 'OPEN',key,i,'of',len(raw[0]),'groups',list(map(len,gs)),'q',q,'mandatory/fooling',a0,na,flush=True);continue
   res=subprocess.run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True);assert 's VERIFIED'in res.stdout;tar=h/'polar_ranktwo2_drat'/(key+'_'+str(i)+'.gz');tar.parent.mkdir(exist_ok=True);tar.write_bytes(gzip.compress(p.read_bytes(),5));print('PROVED',key,i,'of',len(raw[0]),'q',q,'mandatory/fooling',a0,na,'proof',tar.stat().st_size,flush=True)
if __name__=='__main__':main(tuple(map(int,sys.argv[1:3])),*map(int,sys.argv[3:]))
