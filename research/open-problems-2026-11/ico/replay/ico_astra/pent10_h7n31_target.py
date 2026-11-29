"""Full actual 31-source == 31-physical-vertex, all twelve possible cap geometries. The seventh short need not be outside the deleted pentagon or avoid the extra apex. For the necessary first sweep we do not even use that at most one of these six physical exceptional vertices can be assigned a short."""
from pathlib import Path
import sys,time,subprocess
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];D=h/'pent10_h7n31';O=Path('/tmp/ico_punc9')
def prep(typ):
 L=[]
 for tag in (['s5','flag','free']if typ=='all'else[typ]):
  for i in range(8):
   f=D/f'{tag}{i}.log'
   while not f.exists()or 'PASS weak-sweep region' not in f.read_text():time.sleep(.5)
   L.append(D/f'{tag}{i}.dat')
 out=D/f'shape_{typ}.dat';p=subprocess.run([O/'sweepReduce',out,*L],capture_output=True,text=True,check=True);print(p.stdout,flush=True)
 from facet_puncture_pent8 import targets5
 T=list(targets5());assert len(T)==12
 with (O/f'h7n31_native_{typ}.dat').open('w')as of:
  print(12,file=of)
  for _,fs in T:print(len(fs),*[sum(1<<j for j in f)for f in fs],file=of)
  rows=[t for l in out.open()if(t:=l.split())];print(len(rows),file=of)
  for t in rows:assert list(map(int,t[5:7]))==[31,7];print(t[0],*t[7:],file=of)
 print('PASS actual apex/lateral twelve-stratum halfspace target file',typ,len(rows),flush=True)
def go(typ,k):
 f=O/f'h7n31_native_{typ}.dat';assert f.exists()
 subprocess.run([O/f'p9_31late{k}',f,'x'],check=True)
if __name__=='__main__':
 if sys.argv[1]=='--prep':prep(sys.argv[2])
 else:go(sys.argv[1],int(sys.argv[2]))
