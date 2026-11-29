"""Compress any independently valid full set of native prices to greedy set cover; the separate verifier must regenerate the Cramer atlas and max payoffs."""
from pathlib import Path
import ctypes,numpy as np,json,sys
def run(ty,cd,tag):
 w=Path(cd);L=np.load(w/f'{tag}.npy');n=len(L);N=(w/f'{ty}16.bin').stat().st_size//20;M=np.memmap(w/f'{ty}16.bin',dtype=np.uint8,mode='r');I=ctypes.c_void_p;P=lambda a:a.ctypes.data_as(I);K=ctypes.CDLL(str(w/'price16.so'));K.price.argtypes=[I,ctypes.c_int,I,I,I];best=np.empty(65536,dtype='i');ix=best.copy();W=[np.array(json.load(open(f)),dtype='i')for f in sorted((w/f'{ty}-{tag}-prices').glob('y*.json'))];s=np.arange(1,128,dtype=int);E=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];d=np.r_[7-sum((s>>i^s>>j)&1 for i,j in E),[3]*5,[4]*10];sets=[]
 for y in W:
  K.price(P(M),N,P(y),P(best),P(ix));bits=np.packbits(d@y>best[L].astype('int64').sum(axis=1),bitorder='little');sets.append(int.from_bytes(bits.tobytes(),'little'))
 left=(1<<n)-1;sel=[]
 while left:
  j=max(range(len(W)),key=lambda i:(sets[i]&left).bit_count());nz=(sets[j]&left).bit_count()
  if not nz:break
  sel.append(j);left&=~sets[j]
 print('set cover',ty,tag,n-left.bit_count(),'of',n,len(W),'->',len(sel),flush=True)
 if left:return
 path=Path(__file__).resolve().parent/f'certificate_examples/seven19_survivor_{ty}_{tag}.json';path.write_text(json.dumps([[[int(i),int(W[j][i])]for i in np.flatnonzero(W[j])]for j in sel],separators=(',',':')))
if __name__=='__main__':run(*sys.argv[1:])
