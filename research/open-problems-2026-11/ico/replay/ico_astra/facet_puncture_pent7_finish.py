"""On unfinished 7-direction pentagon puncture flags, require one simultaneous bijection from all 30 selected circuits to the real 30 old vertices with EXACT traces of all 31 retained original physical facets (unknown cap-only circuit images remain free). No original-missing-face constraint is added."""
from pathlib import Path
import sys,subprocess,os,time
from collections import defaultdict,Counter
from inspect import getsource
from facet_puncture_n31_face import cmp,fs,D,h
O=Path('/tmp/ico_punc9');
def run(k,step):
 A=set()
 for i in range(4):
  for l in(D/f'pent7_flags{i}.log').open():
   if l.startswith('OPEN '):A.add(int(l.split()[1]))
 P=(O/'pent7_domains.dat').read_text().splitlines()[3:];T=[tuple(v)for i,v in enumerate(fs)if i!=0];assert len(T)==31 and len(P)==9225
 f=(h/'facet_puncture_n31_face.py').read_text();f=f.replace('for rd in range(3):','for u in fs[0]:domains[u]={i for i in ix if c[i].bit_count()==4}\n for rd in range(3):');nu={'__name__':'cp','__file__':str(h/'facet_puncture_n31_face.py')};exec(f,nu);C=Counter();op=[]
 for a in sorted(A):
  if a%step!=k:continue
  js=list(map(int,P[a].split()));assert js[0]==a;z,n=nu['cmp'](js[1:],T);C[z]+=1
  if z=='SAT':op.append(a)
  print('checked',a,z,n,flush=True)
 print('PASS cross-face simultaneous completion on all residuals',len(A),'shard',k,'status',C,'surviving',op,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
