"""Restrict each geometric price to the projected roles genuinely needed by a deterministic assigned partition. An independent checker can ignore price/role cross-entries outside these scopes, without granting any such maxima a spurious small value."""
import numpy as np,json
from pathlib import Path
import sys
def go(ty,dr):
 r=Path(dr);p=Path(__file__).resolve().parent/'certificate_examples';q=p/f'seven19_survivor_{ty}_T13.json';Y=json.loads(q.read_text());Y=Y['prices']if isinstance(Y,dict)else Y;a=np.load(r/f'{ty}-T13-assignprice.npz');ww=a['w'];lookup={s.tobytes():i for i,s in enumerate(ww)};li=np.load(r/'T13.npy');inv=np.zeros(65536,dtype='H');inv[a['r']]=np.arange(len(a['r']));L=inv[li];W=a['m'];C=a['t'];alive=np.arange(len(L));s=[];tail=set(map(int,json.loads((p/f'seven19_survivor_{ty}_T13_tail.json').read_text())['templates']));M=np.memmap(r/f'{ty}16.bin',mode='r',dtype=[('mask','<u8',2),('base','<u2'),('flag','<u2')]);count=np.bincount(M['base'],minlength=65536);cost=0
 for row in Y:
  y=np.zeros(142,dtype='i');u,v=zip(*row);y[list(u)]=v;j=lookup[y.tobytes()];ok=C[j]>W[j,L[alive]].sum(axis=1);scope=np.unique(li[alive[ok]]).tolist();assert scope;s.append(scope);alive=alive[~ok];cost+=count[scope].sum()
 assert set(alive)==tail;print('real price and row work',cost,'instead of',len(Y)*count[np.unique(li)].sum(),'after scope partition',len(Y),'prices',len(tail),'terminal sets',flush=True);q.write_text(json.dumps({'prices':Y,'scopes':s},separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
