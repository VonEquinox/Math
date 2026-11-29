from pathlib import Path
import sys,numpy as np,json
def go(src,pro,dr,fd):
 R=np.unique(np.load(src)['raw']%np.uint64(1<<32)).astype(np.uint32);Z=np.unpackbits(R.view(np.uint8).reshape(-1,4),axis=1,bitorder='little');T,K=json.load(open(pro));li={tuple(x):j for j,x in enumerate(T)};sigs=Z@np.array([[int(min(s.bit_count(),6-s.bit_count())==i)for i in (1,2,3)]for s in range(32)]);lo=[(li[tuple(x)],h)for h,x in zip(R,sigs)if x.sum()<12];print(len(lo),file=fd)
 for j,h in lo:print(j,int(h),file=fd)
 rem=[int(p.stem[4:])for p in sorted(Path(dr).glob('case*.json'))if json.load(open(p))['st']=='open'];print(len(rem),file=fd)
 for k in rem:
  e,ss=K[k];l=[j for j,m in ss if sum(T[j])<12 for _ in range(m)];assert all(T[j]==[3,6,3]for j,m in ss if sum(T[j])>=12);print(k,*e,10-len(l),len(l),*l,file=fd)
if __name__=='__main__':go(*sys.argv[1:4],sys.stdout)
