"""Build and exactly recheck the weighted integer multicover. Only successful exhaustive NONE logs count. Low/nonpositive old singleton bounds always allow repeated rectangles. All pair charges checked against Q(phi) strict determinants first."""
from gamma_dd_census import E,er,ec,catalog,audit,here
from gamma_dd_weak import pairs
from fractions import Fraction as F
import numpy as np
from pathlib import Path
from ten_joint_refined_gap import D
from io import StringIO
import subprocess,lzma,json,sys,time
h=here
def verify(X,solve0=False,C=1500000):
 d=list(map(int,X['key'].split('_')));Y,n,_=catalog(d,'/tmp/ico_gam_dd');assert n==X['nr']and len(Y)==X['ny'];V=np.asarray(Y,dtype=np.uint64);M=((V[:,0]>>er)&(V[:,1]>>ec)&1).astype(np.uint8);xx=X['w2'];PP=pairs();assert all(j in PP[i]and type(w)is int and w>0 for i,j,w in xx);W=np.array([0]*len(E)+[v for i,j,v in xx],dtype=np.int64);en=len(E);rr=int(len(W));A=np.vstack((M,np.stack([M[i]|M[j]for i,j,v in xx])))if xx else M
 for i,v in X['w1']:assert type(v)is int and v>0;W[i]+=v
 load=W@A;de=int(W[:en].sum()+2*W[en:].sum());ca=int(max(load));assert [de,ca]==X['cost'];
 if de>11*ca:return 'STRICT',0
 if not solve0:return 'weak',0
 assert de>10*ca;# repetitions are safe for every case and avoid relying on old ordinary bounds
 b=StringIO();print(en,rr,len(Y),ca,0,file=b)
 for i,v in enumerate(W):print(1 if i<en else 2,int(v),file=b)
 for q in PP:print(len(q),*q,file=b)
 for q in A.T:
  z=np.flatnonzero(q).tolist();print(len(z),*z,file=b)
 p=subprocess.run(['/tmp/ico10globalIndependentStable',str(C)],text=True,input=b.getvalue(),capture_output=True,check=True);return p.stdout.strip(),len(Y)
def loop(sh,mod,cap,epoch):
 dest=D/f'secondVerified_{sh}_{mod}_{cap}.log';past=set()
 if dest.exists():
  for l in dest.open():
   a=l.split();
   if a and a[0]=='VERIFIED'and a[2]in('NONE','STRICT','OPEN','RELAXATION'):past.add(a[1]);
 with dest.open('a')as out:
  while True:
   work=[]
   for f in D.glob('refined_*_4.jsonl'):
    for l in f.open():
     if not l.endswith('\n'):continue
     x=json.loads(l);key=x['key'];i=x['index'];
     if i%mod!=sh or key in past:continue
     if x['cost'][0]<=11*x['cost'][1]:work.append(x)
   if not work:
    if not epoch:break
    if len(list(D.glob('run*.log')))==4 and all('PASS only exact'in p.read_text()for p in D.glob('run*.log')):break
    time.sleep(3);continue
   for x in work:
    try:st,nn=verify(x,True,cap);print('VERIFIED',x['key'],st,'rects',nn,flush=True,file=out);past.add(x['key'])
    except Exception as e:print('NOT VERIFIED',x['key'],repr(e),flush=True,file=out);past.add(x['key'])
if __name__=='__main__':loop(*map(int,sys.argv[1:]))
