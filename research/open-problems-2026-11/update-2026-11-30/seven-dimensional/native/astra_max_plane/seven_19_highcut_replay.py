"""Verify 53 high-cut graphs for the unresolved (7,7,19). Rebuild the fixed graph, cut restrictions, full above-threshold native real incidence, partial search trees, and all integer dual prices. scipy is used nowhere in the final three proofs."""
from pathlib import Path
import sys,subprocess,numpy as np,gzip,json,os,tempfile
from itertools import combinations
from seven_variable_dual import verify
P=Path(__file__).resolve().parent;C=P/'certificate_examples'/'seven_19_highcuts';nativecode=P/'seven_graph_fiber_general.cpp'
def main(work):
 w=Path(work).resolve();w.mkdir(parents=True,exist_ok=True)
 def exe(n,src,flags=()):
  d=w/n;subprocess.run(['c++','-O3','-std=c++17',*flags,str(P/src),'-o',d],check=True);return d
 cb=exe('cramer','seven19_cramer_catalog.cpp');subprocess.run([cb,P/'seven_augmented_orbits.tsv'],check=True)
 gbin=exe('graphs','seven_cut_graphs_k7.cpp');gfile=w/'graphs';gfile.write_bytes(subprocess.check_output([gbin]));edges=list(combinations(range(8),2));gg=[(int(a),int(p))for a,p,tr in (l.split()for l in gfile.read_text().splitlines())if int(p)>=11];assert len(gg)==53
 eng=exe('space','seven_graph_fiber_general.cpp');f=open(gfile);res=subprocess.check_output([eng,'11','13','50000','0','1',w/'unexpected','7','19'],stdin=f).decode();(w/'native.log').write_text(res);proved={int(l.split()[1])for l in res.splitlines()if l.split()[4]=='no'};assert not any(' yes 'in l for l in res.splitlines());print('native',len(proved),'of',len(gg),flush=True)
 pric=exe('pricing','seven_priced_columns.cpp');mpi=1524;file=w/'cols'
 with file.open('wb')as f:subprocess.run([pric,'write',P/'seven_augmented_orbits.tsv',str(mpi)],check=True,stdout=f)
 sub=subprocess.Popen([pric,'query',file,str(mpi)],stdin=-1,stdout=-1,text=True);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28;cat=np.memmap(file,mode='r',dtype=dt)
 # byte-table exact linear forms. Round nowhere. Check integer scores bounded below signed-32 limit by each nonnegative y sum.
 import ctypes
 lib=ctypes.CDLL(str(exe('price.so','seven_byte_price.cpp',('-shared','-fPIC')))).seven_price;lib.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3;T=np.unpackbits(np.arange(256,dtype=np.uint8).reshape(-1,1),axis=1,bitorder='little').astype('int32').T
 with gzip.open(C/'native_prices.json.gz','rt')as h:props=json.load(h)
 for g,p in gg:
  if g in proved:continue
  assert str(g)in props;weights=np.array(props[str(g)],dtype=np.int32);ec=[(a,b)for j,(a,b)in enumerate(edges)if g>>j&1];t=19-p;r=np.array([max(0,7-sum(((s>>a)^(s>>b))&1 for a,b in ec))for s in range(1,128)])
  sub.stdin.write(f'{g} 7 19\n');sub.stdin.flush();lb,n,all=map(int,sub.stdout.readline().split());assert all==1;idx=np.fromstring(sub.stdout.readline(),dtype=int,sep=' ');assert len(idx)==n;A=np.ascontiguousarray(cat[idx]['h']).view(np.uint8).reshape(n,16)
  for y in weights:
   assert y.min()>=0 and y.sum()<2**30;tab=np.ascontiguousarray(np.r_[0,y].astype(np.int32).reshape(16,8)@T);s=np.empty(len(A),dtype=np.int32);lib(len(A),A.ctypes.data,tab.ctypes.data,s.ctypes.data);M=int(s.max());D=int(r@y)
   if D>t*M:proved.add(g);break
   Z=s>=D-(t-1)*M;A=A[Z];idx=idx[Z]
  if g in proved:continue
  print('pack reconstructed',g,len(A),flush=True);fn=w/f'g{g}.npz';np.savez_compressed(fn,remainder=t,req=r,v=cat[idx]['v'],bits=A,weights=weights,complete=True)
  env=dict(os.environ,SEVEN_IGNORE_CHARGE='1');subprocess.run([sys.executable,P/'seven_pack_cp_input.py',w,fn],check=True,env=env);verify(w/f'g{g}.dat',C/f'g{g}.nocharge.json.gz');proved.add(g)
 assert len(proved)==len(gg);print('all 53 high graphs excluded; no assertion about 2..10 cuts')
if __name__=='__main__':main(sys.argv[1])
