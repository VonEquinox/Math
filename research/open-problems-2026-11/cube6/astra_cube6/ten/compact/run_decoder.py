from orbit_excess import *
import subprocess,concurrent.futures,argparse
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--jobs',type=int,default=3);ap.add_argument('--family',type=int,default=-1);a=ap.parse_args()
jobs=[]
for j,(tys,h,b)in enumerate(family):
 if a.family not in(-1,j):continue
 for i,axs in enumerate(systems(tys)):
  if pre(axs,b):jobs.append((j,i,axs,h,b))
def run(q):
 j,i,axs,h,b=q;inp=' '.join(map(str,(*b,h,len(axs))))+'\n'+''.join(' '.join(map(str,v))+'\n'for v in axs)
 z=subprocess.run([P/'triangle_decoder'],input=inp,text=True,capture_output=True,check=True)
 for l in z.stdout.splitlines():print(j,i,l,flush=True)
with concurrent.futures.ThreadPoolExecutor(a.jobs)as pp:list(pp.map(run,jobs))
