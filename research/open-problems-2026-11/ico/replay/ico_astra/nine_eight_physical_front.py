"""Latest original five-dimensional? NO: exact nine projective direction subclass of SIX-DIMENSIONAL original-shore, ELEVEN source slots, exactly EIGHT geometric triple incidences. Filter by all physically eligible failures and conic contractions and by exact native 30-point assignment, keeping cutoffs conditional. Can optionally use all two-shore single-deletion Hall theorem for the tested rectangle upper envelopes; no new full rank asserted."""
from pathlib import Path
from collections import Counter
import sys,inspect,json,gzip,os,subprocess
import nine_seven_source_contractions as c
from nine_seven_physical import mk
h=Path(__file__).resolve().parent;D=h/'nine_eight'
def prep(k):
 L=(D/f'type{k}.dat').read_text().splitlines();need={int(s.split()[1])for s in L};r={i:list(map(int,x.split()[2:]))for i,x in enumerate((h/'nine_one_opp/rankcharts.dat').open())if i in need};assert set(r)==need;src=inspect.getsource(c.run);a=src.index(" O=h/");b=src.index(";T=list(combinations",a);src=src[:a]+' R=rank'+src[b:];src=src.replace("for l in (O/f'reduced{tag}.dat').open():","for l in records:");src=src[:src.index(" (O/f'contract{k}.json').write_text")]+' return result\n';env=c.__dict__|dict(rank=r,records=L);exec(src,env);closed=env['run'](8);args=[];status={};C=Counter()
 for l in L:
  s=l.split();i=int(s[0]);N=int(s[5]);hh=int(s[6]);typ=sum(u=='c'for u in s[4]); # pure axis count (two pure or one)
  if i in closed:status[i]='contraction';C[status[i]]+=1;continue
  if N>=41:status[i]='all-nine-N41up';C[status[i]]+=1;continue
  t,stat,B=mk(l,r,80+k);assert t==i;status[i]=stat;C[stat]+=1;args.extend(B)
 (D/f'proof{k}.json').write_text(json.dumps(status,separators=(',',':')));(D/f'contract{k}.json').write_text(json.dumps(closed,separators=(',',':')))
 with gzip.open(D/f'args{k}.gz','wt')as f:json.dump(args,f,separators=(',',':'))
 print('PASS physical actual failure contractions with all 11-slot table support profiles',k,len(L),'coverage',dict(C),'native alternatives',len(args),flush=True)
def run(k,j,st,cap):
 needed=set()
 for f in D.glob(f'star{k}_*.log'):
  for l in f.open():
   q=l.split()
   if q and q[0]=='finished'and q[-1]=='NONE':needed.add(int(q[1]))
 B=json.load(gzip.open(D/f'args{k}.gz','rt'));B=[r for r in B if r[0]not in needed];seen=set()
 for f in D.glob(f'native{k}_*.log'):
  for l in f.open():
   q=l.split()
   if q and q[-1]=='NONE':seen.add(q[0])
 # Sort first, then shard: all workers should see identical fixed candidate list. A concurrently growing star file only enlarges safe skip information but may change shard partition. Ledger checks per-tag actual NONE, never assumes all by session exit.
 Q=sorted(B,key=lambda w:(w[3],w[2],-w[1].bit_count(),w[0],w[1]));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])]
 with(D/f'native{k}_{j}.log').open('a')as out:
  for w in Q:
   if w[0]%st!=j or w[4].split()[0]in seen:continue
   subprocess.run(['/tmp/ico9sixpure/robustNative',str(cap),'8'],input='\n'.join(H+['1',*w[4:]])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=out,stderr=subprocess.DEVNULL,check=True)
if __name__=='__main__':
 if len(sys.argv)==2:prep(int(sys.argv[1]))
 else:run(*map(int,sys.argv[1:]))
