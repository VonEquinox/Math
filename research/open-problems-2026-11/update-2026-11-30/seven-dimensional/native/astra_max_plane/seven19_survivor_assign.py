"""Integral matching-slot certificates, not a fractional aggregate. For each of the three disjoint mandatory folds identify any three distinct noncut rows creating genuine cuts. Even if a fold creates more, three may be chosen; no row can serve two disjoint folds. Conditional on the integer assignment of these nine specified roles, already computed integer prices get tighter role maxima."""
from seven19_survivor_conflicts import dt
from four15_real_templates import C,E
import numpy as np,sys,ctypes,json,os,time
from pathlib import Path
from itertools import combinations
from functools import cache
def build(ty,root):
 r=Path(root);A=np.memmap(r/f'{ty}16.bin',dtype=dt,mode='r');tag='T13';L=np.load(r/f'{tag}.npy');rows=np.unique(L);inv={int(v):i for i,v in enumerate(rows)};K=ctypes.CDLL(str(r/'price16.so'));P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p];bi=np.empty(65536,dtype='i');ix=bi.copy();sources=sorted((r/f'{ty}-{tag}-prices').glob('y*.json'));cache=r/f'{ty}-T13-assignprice.npz';S=np.arange(1,128,dtype='i');G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>i^S>>j)&1 for i,j in G),[3]*5,[4]*10];t=np.where((A['flag']&7)>0)[0];X=A[t];bits=np.unpackbits(X['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];Xf=(X['flag'][:,None]>>np.arange(15))&1;F=np.c_[bits,Xf];Cidx=[[(X['base']==h)&((X['flag']&(1<<j))>0)for j in range(3)]for h in C];W=[];T=[];M=[];U=[];
 if cache.exists():
  u=np.load(cache);assert np.array_equal(u['r'],rows);W=u['w'].tolist();T=u['t'].tolist();M=u['m'].tolist();U=u['u'].tolist()
 start=len(W)
 for f in sources[start:]:
  y=np.array(json.load(open(f)),dtype='i');K.price(P(A),len(A),P(y),P(bi),P(ix));v=F@y;M.append(bi[rows].tolist());T.append(int(D@y));mx=[[int(np.max(v[a],initial=-100000000))for a in z]for z in Cidx];U.append(mx);W.append(y.tolist())
 np.savez_compressed(cache,w=np.array(W,dtype='i'),t=np.array(T,dtype='i'),m=np.array(M,dtype='i'),u=np.array(U,dtype='i'),r=rows)
 print('exact price rows',len(W),'new',len(W)-start,'template base roles',len(rows),'matched sheets',len(t),flush=True);return rows,np.array(T,dtype='i'),np.array(M,dtype='i'),np.array(U,dtype='i'),L
def assignments(edges,den):
 # 3 distinct slots on each match (same base role may occur several times). Sort the result into multiplicities before deduplication.
 R=tuple(C.index(int(h))for h in edges);K=[tuple(i for i,r in enumerate(R)if den[r,j]>-1000000)for j in range(3)];Q=set()
 for a in combinations(K[0],3):
  aa=set(a)
  for b in combinations([v for v in K[1]if v not in aa],3):
   used=aa|set(b)
   for c in combinations([v for v in K[2]if v not in used],3):
    sig=tuple(sorted(3*R[i]+z for z,sub in enumerate((a,b,c))for i in sub));Q.add(sig)
 if not Q:return np.zeros((0,30),dtype=np.int8)
 return np.array([[row.count(j)for j in range(30)]for row in sorted(Q)],dtype=np.int8)
def go(ty,r,manual=None):
 rows,target,M,U,L=build(ty,r);iv=np.zeros(65536,dtype='i');iv[rows]=np.arange(len(rows));li=iv[L];base=np.zeros(len(L),dtype='i')-100000000;R=Path(r)
 for t,m in zip(target,M):base=np.maximum(base,t-m[li].sum(axis=1))
 qq=np.flatnonzero(base<=0).tolist()if manual is None else json.loads(Path(manual).read_text());print('true unseparated before matching',len(qq),flush=True);qleft=[];swept=0;cnt=0;maxleft=0;rt=[];gener={};vg=np.array([M[:,iv[h],None]-U[:,i,:]for i,h in enumerate(C)],dtype=np.int32).transpose(1,0,2).reshape(len(M),30);ve=(U[0]>-1000000);vg=np.clip(vg,0,10000000)
 for k in qq:
  ed=tuple(L[k,:11]);assert all(h in C for h in ed);At=gener.get(ed)
  if At is None:At=assignments(ed,U[0]);gener[ed]=At
  c0=target-M[:,li[k]].sum(axis=1);order=np.argsort(-c0);rows0=np.arange(len(At));tot=len(rows0)
  for ii in order:
   if not len(rows0):break
   zz=At[rows0]@vg[ii]+c0[ii];rows0=rows0[zz<=0]
  if len(rows0):qleft.append(k);maxleft=max(maxleft,len(rows0));rt.append([int(k),At[rows0].tolist()])
  cnt+=len(rows0);swept+=tot
 print('certified or residual',ty,'isolated projected templates open',len(qleft),'of',len(qq),'individual integer matching assignments alive',cnt,'of',swept,'worst',maxleft,flush=True)
 (R/f'{ty}-trueassign-residual').write_text(json.dumps(qleft));(R/f'{ty}-trueassign-tail').write_text(json.dumps(rt,separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
