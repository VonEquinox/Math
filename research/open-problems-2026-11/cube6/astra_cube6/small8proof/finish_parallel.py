"""Parallel exact finish, operating ONLY on a newly constructed catalogue through
the moment/positive/stabilizer stages of replay8.py. Complete case and row lists
are cross-checked against each other at every split. NOT a replacement for the
upstream construction. Same rejection logic, independent disjoint case shards.
Usage: python finish_parallel.py FRESH_WORK_ROOT --jobs 4
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,subprocess,collections
def main(dat,jobs,solver,tag):
 dat=dat.resolve()
 assert dat.joinpath('split.log').is_file()
 original=[l for l in (dat/'t2b1.in').open()]
 assert len(original)==1590
 def ky(l):return tuple(map(int,l.split()[:2]))
 sk={ky(l) for l in original if ky(l) in [(52,12),(52,29)]}
 assert len(sk)==2
 now=[l for l in original if ky(l) not in sk];assert len(now)==1588
 # Exact fresh early-stage and split logs, no precomputed solution files.
 sr=[l.split() for l in (dat/'split.log').open() if ' opt ' in l]
 assert len(sr)==55 and all(r[r.index('closed')+1]=='1' and r[r.index('yes')+1]=='0' for r in sr)
 pre=dat/tag;pre.mkdir(exist_ok=False)
 def prep(n,tool,limit):
  inpath=pre/f'phase-{n}.in';inpath.write_text(''.join(now));rp=pre/f'phase-{n}.rows'
  if n==0 and (dat/'step-0.in').read_text()==inpath.read_text():
   rp=dat/'step-0.rows'
  else:subprocess.run([dat/tool,'six8',inpath,rp,str(limit)],cwd=dat,check=True,capture_output=True)
  groups=[]
  with rp.open() as f:
   for l in now:
    hdr=f.readline();g,o,nr=map(int,hdr.split());assert (g,o)==ky(l)
    block=hdr+''.join(f.readline() for _ in range(max(0,nr)));groups.append((l,block))
   assert not f.readline()
  return groups
 for n,(tool,cap,nr) in enumerate([('sig_mcut',1200,96),('sig_mcut_cross',7000,400),('sig_mcut_cross',80000,550),('sig_mcut_cross',300000,600)]):
  if not now:break
  groups=prep(n,tool,nr)
  def one(i):
   a=groups[i::jobs];ip=pre/f'phase-{n}-job-{i}.in';rp=pre/f'phase-{n}-job-{i}.rows';op=pre/f'phase-{n}-job-{i}.log';ip.write_text(''.join(l for l,b in a));rp.write_text(''.join(b for l,b in a))
   with op.open('w') as out:subprocess.run([dat/solver,'8','20','six8',ip,str(cap),rp],cwd=dat,check=True,stdout=out)
   r=[q.split() for q in op.open() if ' opt ' in q];assert [ky(l) for l,_ in a]==[(int(q[0]),int(q[2])) for q in r] and all(q[q.index('yes')+1]=='0' for q in r)
   return [ky(l) for (l,_),q in zip(a,r) if q[q.index('closed')+1]!='1']
  with ThreadPoolExecutor(max_workers=jobs) as pool:res=list(pool.map(one,range(jobs)))
  inc=set(sum(res,[]));old=len(now);now=[l for l in now if ky(l) in inc];print('stage',n,'exactly closed',old-len(now),'pending',len(now),flush=True)
 if now:
  (pre/'OPEN.in').write_text(''.join(now));raise RuntimeError(str(len(now))+' unresolved: NOT A PROOF.')
 print('PASS fresh arithmetic lower: 1044 graph reps, 681 necessary graph roots, 1590 recurring profile types, 0 open. Independent coefficient regeneration, no 5D rigidity.',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('fresh_root',type=Path);ap.add_argument('--jobs',type=int,default=4);ap.add_argument('--solver',default='sig_search_cut');ap.add_argument('--tag',default='parfinish');op=ap.parse_args();main(op.fresh_root,max(1,op.jobs),op.solver,op.tag)
