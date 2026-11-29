from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,os,json,hashlib
p=Path(__file__).resolve().parent;sup=p.parents[2]/'pair_small_exact';X=p/'k13m32';J=json.loads((X/'all.json').read_text());phase=int(sys.argv[1]);hlo=int(sys.argv[2]);hhi=int(sys.argv[3]);cap=float(sys.argv[4]);off=int(sys.argv[5])if len(sys.argv)>5 else 0;parts=int(sys.argv[6])if len(sys.argv)>6 else 1
cs=[]
def gen(z,i,v):
 if i==6:cs.append(tuple(1-u for u in v+(z,)))
 else:
  for b in range(z+1):gen(z-b,i+1,v+(b,))
gen(5,0,());env={**os.environ,'TARGET_K':'13','TARGET_M':'32'};counters=[0,0,0]
items=[(i,q)for i,q in enumerate(J)if bool(q[9][0])==phase and hlo<=q[7]<=hhi and i%parts==off]
if os.environ.get('ALLOW_IDS'):
 aid=set(map(int,Path(os.environ['ALLOW_IDS']).read_text().split()));items=[(i,q)for i,q in items if i in aid]
items.sort(key=lambda v:(v[1][1]+v[1][2]+v[1][3],v[1][4],abs(v[1][5]-2),v[0]));print('complete allowed ranges only',phase,hlo,hhi,parts,off,len(items),flush=True)
for i,(cf,a,b,c,e,P,T,h,G,R,l,ss)in items:
 dest=X/f'{i}.done';yes=X/'TRUE.json'
 if yes.exists():break
 if dest.exists():continue
 with TemporaryDirectory(dir=X,prefix='hot-') as top:
  t=Path(top);A=t/'up.j';B=t/'lo.j';hi=t/'hi';lo=t/'lo';A.write_text(f'{X/cf} {a} {b} {c} {e} {P} {hi}\n');B.write_text(f'{X/cf} {hi} {lo}\n')
  try:
   z=subprocess.run(['/tmp/euler-stricthigh-all',A],env=env,timeout=cap or None,stdout=subprocess.DEVNULL);assert not z.returncode
   z=subprocess.run(['/tmp/euler-strictlow-all',B],env=env,timeout=cap*3 or None,stdout=subprocess.DEVNULL)
  except subprocess.TimeoutExpired:counters[1]+=1;continue
  if z.returncode==7:
   ids=list(map(int,next(l for l in lo.read_text().splitlines()if l.startswith('TRUE')).split('original ids')[-1].split()));rr=([R]if R[0]else[])+[(1,cs[j])for j in ids];y=[sum(sum(c[i]for i in range(6)if v>>i&1)==d for d,c in rr)for v in range(64)];assert len(rr)==32 and y[0]==0 and y[3]==h and min(y[s]for s in range(1,64)if s!=3)>=13
   fn=p.parents[1]/'positive_real_spectrum'/f'{"free"if h else "strict"}-k13-m32.json';v=dict(k=13,m=32,actual_h=h,group=f'complete outer iteration {i}',planes=rr,hits=y);yes.write_text(json.dumps(v,separators=(',',':')));fn.write_bytes(yes.read_bytes());print('TRUE',i,h,flush=True);break
  assert not z.returncode;alllo=lo.read_text();A0=list(map(int,hi.open().readline().split()));ls=alllo.splitlines();assert len(ls)==A0[-1]+1 and ls[-1].startswith(f'COMPLETE {h} range 0 {A0[-1]} labels {A0[-2]}')and ls[-1].endswith('native systems zero');v=[i,cf,R,ss,l,A0,ls[-1],hashlib.sha256(alllo.encode()).hexdigest()];dest.write_text(json.dumps(v,separators=(',',':')));counters[0]+=1
  if counters[0]%20==0:print('done/timeout',counters[:2],flush=True)
print('completed this invocation',counters,flush=True)
