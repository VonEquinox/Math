from original_balanced_real import go
from polar_threelevel_pencils import div,sub,neg,O
from pathlib import Path
import os,sys,subprocess,tempfile,collections
h=Path(__file__).resolve().parent
def main():
 os.chdir(h);go();subprocess.run([sys.executable,'make_original_balanced_crosscheck.py'],check=True)
 dirs={}
 with tempfile.TemporaryDirectory(prefix='original20')as tmp:
  pr=Path(tmp)/'chk';subprocess.run(['g++','-O3','-std=c++20','original_balanced_crosscheck.cpp','-o',pr],check=True)
  for i,(a,b)in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
   q=subprocess.run([pr],input=(h/f'original_balanced_all_data_{i}.dat').read_text(),text=True,capture_output=True,check=True);L=q.stdout.splitlines();f=L[-1];assert 'PASS independent original' in f
   di={tuple(map(int,p.split(':')[:2])):int(p.split(':')[2])for p in f.split(' hist ')[1].split()};assert min(j for k,j in di)==20
   for l in L[:-1]:
    if not l.startswith('W '):continue
    z=l.split();t,w,wa,wb,xa,xb,ya,yb=map(int,z[1:9]);assert t in(0,3)
    h0,x,y=(wa,wb),(xa,xb),(ya,yb);r=(sub(h0,y),sub(y,x)if a==1 else neg(sub(y,x)),x if b==1 else neg(x));p=next(z for z in r if z!=O);r=tuple(div(v,p)for v in r);assert r not in dirs or dirs[r]==w;dirs[r]=w
   print(f,flush=True)
 (h/'original_balanced_le22.dat').write_text(''.join(' '.join(map(str,[w,*[v for z in r for v in z]]))+'\n'for r,w in sorted(dirs.items())))
 print('PASS all real original 32x30 balanced rank-five height directions exact global minimum20, OPEN-2D all 30, all non-isolated are at least 26. Distinct projective isolated directions by width',dict(collections.Counter(dirs.values())),flush=True)
if __name__=='__main__':main()
