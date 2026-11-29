from actual_saturation import *
from itertools import product

def run():
 _,file=prep();vals=sorted({v for f,v,z in orbs},key=fl);rats=sorted({div(a,b)for a,b in product(vals,repeat=2)},key=fl);scale=sorted({div(q,(k,0))for q in rats for k in range(1,5)}|{(0,0)},key=fl);sf='/tmp/ico_coords_table';
 with open(sf,'w')as f:
  f.write(f'{len(rats)} {len(scale)}\n');f.write(' '.join(str(fl(z))for z in rats)+'\n');f.write(' '.join(str(fl(z))for z in scale)+'\n');f.write(' '.join(str(int(sign(sub(y,x))<=0))+' '+' '.join(str(int(sign(sub(mul((k,0),y),x))>=0))for k in range(1,5)) for x in rats for y in scale)+'\n')
 pg='/tmp/ico_coord';subprocess.run(['g++','-O3','-std=c++17',str(here/'threshold_coordinate.cpp'),'-o',pg],check=True);z=np.memmap('/tmp/ico_threshold_profiles.bin',dtype=np.float64,mode='r').reshape(-1,60);d=np.load(RFILE)['sizes'];target=np.concatenate([d*i for i in range(1,6)]+[d]);ids=set(map(int,np.linspace(0,len(z)-1,4000,dtype=int)));more=[];meta=[]
 for it in range(100):
  ix=sorted(ids);mat=z[ix];
  if more:mat=np.vstack([mat,*more]);
  ans=linprog(-target,A_ub=mat,b_ub=np.ones(len(mat)),bounds=[(0,None)]*50+[(None,None)]*10,method='highs');assert ans.success
  w=ans.x;score=z@w;print('it',it,'coords',len(mat),'dual upper',-ans.fun,'baseline max',score.max(),flush=True)
  if -ans.fun<10.9999:
   print('Stopped: finite-atom numerical upper below 11; not a rank lower.',flush=True)
   lam=-ans.ineqlin.marginals;pool=list(ix)+meta;assert len(pool)==len(lam);tight=mat@w;take=[(pool[i],float(lam[i]),float(tight[i])) for i in range(len(lam)) if lam[i]>1e-9 or tight[i]>0.9995];(here/'threshold_primal_candidates.json').write_text(json.dumps(take)+'\n');return
  bad=np.argpartition(score,-500)[-500:];ids.update(int(i)for i in bad if score[i]>1+1e-8)
  if score.max()>1.005:continue
  s=subprocess.run([pg,file,sf],input=f'{193+it} 700 '+' '.join(map(str,w))+'\n',text=True,capture_output=True,check=True);print(s.stderr.strip(),flush=True)
  if s.stdout.strip():
   pairs=[l.split('|')for l in s.stdout.splitlines()];more.append(np.array([list(map(float,a.split()))for a,b in pairs]));meta.extend([list(map(int,b.split())) for a,b in pairs])
  elif score.max()<=1+1e-7:print('No violation on entire pivot-scale optimized remaining shore; continuum pricing open!',flush=True);return
if __name__=='__main__':run()
