"""Restricted numerical scouting, NEVER an impossibility proof. Write only converged candidate matrices."""
from pathlib import Path
import json,numpy as np,time,os,sys,math
from scipy.optimize import nnls
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
import warnings
warnings.filterwarnings('ignore',category=ConvergenceWarning)
T=Path(__file__).resolve().parent/'nativeGraph';z=json.load((T/'K4forced18.json').open());S=np.array([[a+b*(1+5**.5)/2 for a,b in r]for r in z['S']]);S/=S.max()
j,sh,seeds=map(int,sys.argv[1:]);best=1e9
for k in range(j,seeds,sh):
 r=11;cl=NMF(n_components=r,init='random',solver='cd',max_iter=4000,tol=1e-7,shuffle=True,random_state=k);U=cl.fit_transform(S);V=cl.components_;d=np.linalg.norm(S-U@V)
 if d<best:
  best=d;print('numerical candidate',k,'scaled Frobenius',d,flush=True);np.savez_compressed(T/f'guess{j}.npz',U=U,V=V)
 if best<1e-6:break
