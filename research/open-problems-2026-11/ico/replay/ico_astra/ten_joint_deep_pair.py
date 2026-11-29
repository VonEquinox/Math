from ten_joint_refined_gap import calc,indices,D
from collections import Counter
import json,time,sys
def loop(sh,mod):
 pp,qq=indices();dest=D/f'deep_{sh}.jsonl';done=set(json.loads(l)['key']for l in dest.open()if l.endswith('\n'))if dest.exists()else set()
 with dest.open('a')as f:
  while True:
   work={}
   for lf in D.glob('refined_*_4.jsonl'):
    for l in lf.open():
     if not l.endswith('\n'):continue
     x=json.loads(l);d=x['key'];a,b=x['cost'];i=x['index'];
     if i%mod==sh and not d in done and a<=11*b:work[d]=i
   for l in D.glob('integer*.log'):
    for row in l.open():
     w=row.split();
     if len(w)>2 and w[2]=='NONE':work.pop(w[1],None)
   if not work:
    if all('PASS only exact'in(D/f'run{k}.log').read_text()for k in range(4)):break
    time.sleep(4);continue
   for d,i in work.items():
    try:
     r=calc(list(map(int,d.split('_'))),pp,qq,30,72);r['index']=i;a,b=r['cost'];print(i,d,'deep exact',a/b,'strict',a>11*b,'rounds',r['round'],'pair cuts',r['npair'],flush=True);f.write(json.dumps(r,separators=(',',':'))+'\n');f.flush()
    except Exception as e:print('unverified',i,d,repr(e),flush=True)
    done.add(d)
if __name__=='__main__':loop(*map(int,sys.argv[1:]))
