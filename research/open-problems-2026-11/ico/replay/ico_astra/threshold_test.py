from actual_saturation import *
from itertools import product

def run():
 _,file=prep();vals=sorted({v for f,v,z in orbs},key=fl);tf='/tmp/ico_thresh_indicators';
 with open(tf,'w')as w:
  for a,b,c,d in product(vals,repeat=4):
   fc=mul(a,b);fr=mul(c,d);w.write(' '.join(str(int(sign(sub(mul((k,0),fc),fr))>=0)) for k in range(1,5))+'\n')
 pg='/tmp/ico_thresh';subprocess.run(['g++','-O3','-std=c++17',str(here/'threshold_contacts.cpp'),'-o',pg],check=True);pf='/tmp/ico_threshold_profiles.bin';subprocess.run([pg,file,tf,pf],check=True);z=np.memmap(pf,dtype=np.float64,mode='r').reshape(-1,60);d=np.load(RFILE)['sizes'];target=np.concatenate([d*i for i in range(1,6)]+[d]);
 # repeated separation against the entire finite candidate set; no assumptions on actual optimizing continuum
 ids0=np.unique(np.linspace(0,len(z)-1,3000,dtype=int));ids=set(map(int,ids0));
 for it in range(100):
  ix=sorted(ids);mat=z[ix];s=linprog(-target,A_ub=mat,b_ub=np.ones(len(mat)),bounds=[(0,None)]*50+[(None,None)]*10,method='highs');
  if not s.success:
   if it>=5:print('LP failed',s.message);return
   ids.update(map(int,np.linspace(it+1,len(z)-1,15000*(it+1),dtype=int)));continue
  gap=z@s.x;bad=np.argpartition(gap,-800)[-800:];print(it,'cuts',len(ids),'upper over finite candidates',-s.fun,'max row',gap.max(),flush=True)
  if gap.max()<=1+1e-8:print('strength',s.x.reshape(6,10),flush=True);np.save('/tmp/ico_thresh_dual.npy',s.x);return
  ids.update(int(i) for i in bad if gap[i]>1+1e-8)
if __name__=='__main__':run()
