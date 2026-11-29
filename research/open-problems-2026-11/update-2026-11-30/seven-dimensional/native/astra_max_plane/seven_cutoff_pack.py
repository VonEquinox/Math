"""Pack the real positive leaves and no-rounding addition recipes in a single 7D certificate.
Only one dot-product verifier is needed to accept it.
"""
from fractions import Fraction as F
from math import comb
from collections import Counter
import json,sys
from pathlib import Path
from seven_cutoff import go
R=Path(__file__).parent/'certificate_examples'
def binary(k):
 h=[0]+[-(-k//t)for t in range(1,8)];xt={t:sum((-1)**i*comb(t-1,i)*h[7-t+1+i]for i in range(t))for t in range(1,8)}
 assert min(xt.values())>=0
 return {tuple((s>>i)&1 for i in range(7)):xt[s.bit_count()]for s in range(1,128)if xt[s.bit_count()]}
def load(n):
 J=json.loads((R/n).read_text());return {tuple(a['normal']):a.get('mult',a.get('multiplicity'))for a in J['planes']}
def build():
 C=go();sources={};atoms=Counter()
 for j,(k,x)in sorted(C.items()):
  if isinstance(x,tuple):continue
  if x=='zero':a={}
  elif x=='binary':a=binary(k)
  elif x=='393':a=load('tight_cyclic_7_393_g0.json')
  elif x=='six51':
   S=json.loads((R.parent.parent/'astra_cube6'/'cert-51-0.json').read_text());a=Counter()
   for c,t in S.items():
    v=tuple(1-int(i)for i in c[:6])
    for i in range(7):a[v[:i]+(0,)+v[i:]]+=t
   a[(1,)*7]+=51
  else:a=load(x)
  assert sum(a.values())*140==363*k+j
  sources[j]=a;atoms.update(a)
 period=load('first_period_n7_k140.json');atoms.update(period)
 normals=sorted(atoms);ID={v:i for i,v in enumerate(normals)}
 def packed(a):return [[ID[v],c]for v,c in sorted(a.items())]
 cases=[]
 for j,(k,x)in sorted(C.items()):
  row=dict(j=j,k=k)
  if j in sources:row['weights']=packed(sources[j])
  else:row['add']=list(x[1:])
  cases.append(row)
 out=dict(dimension=7,threshold=max(k for k,x in C.values())-139,normals=normals,period=packed(period),cases=cases)
 (R/'seven_eventual_raw_certificate.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('packed leaves',len(sources),'unique planes',len(normals),'threshold',out['threshold'])
if __name__=='__main__':build()
