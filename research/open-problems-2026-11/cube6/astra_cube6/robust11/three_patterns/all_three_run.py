from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
import subprocess as sp,sys
p=Path(__file__).resolve().parent
# all signed patterns sorted by native relabelings; these are multisets, preserving which has multiplicity two
A=[s for s in range(128) if s.bit_count() in(2,3)]
G=[]
for perm in permutations(range(7)):
 z=[0]*128
 for i in range(1,128):z[i]=z[i&(i-1)]|1<<perm[(i&-i).bit_length()-1]
 G.append(z)
U=set(combinations_with_replacement(A,3));O=[];total=len(U)
while U:
 z=min(U);o={tuple(sorted(pi[q]for q in z))for pi in G};assert o<=U;U-=o;O.append((z,len(o)))
assert total==sum(n for z,n in O);print('whole nonsingle triple orbit mass',total,'orbits',len(O),'type census',Counter(len(set(z))for z,n in O),flush=True)
mode=sys.argv[1];folder=p/('all3-'+mode);folder.mkdir(exist_ok=True);filter= int(sys.argv[2]);L=p.parent.parent
for i,(z,mass)in enumerate(sorted(O,key=lambda t:(len(set(t[0])),sum((0,10,2,1)[v.bit_count()] for v in t[0]),t[0]))):
 a,b,c=z
 if len(set(z))!=filter:continue
 budget=3+sum((0,10,2,1)[v.bit_count()] for v in z);assert budget<=9
 for B in range(1+budget//2):
  q=folder/f'{a}-{b}-{c}-B{B}';h=open(str(q)+'.log','w');e=open(str(q)+'-progress.log','w');sp.run([str(p/('all_three'if mode=='first' else'all_three_ind')),*map(str,[a,b,c,B]),str(q)],stdout=h,stderr=e,check=True);h.close();e.close()
  h=open(str(q)+'-low.log','w');sp.run([str(L/('lower_exact' if mode=='first' else'low_replay')),str(q)+'-lower.in'],stdout=h,check=True);h.close()
  n=int(Path(str(q)+'.log').read_text().split()[-1]);last=Path(str(q)+'-low.log').read_text().splitlines()[-1];r=last.split()
  print(i,z,mass,B,n,last,flush=True)
  if mode=='first'and list(map(int,r[3:]))!=[0,0,0,0]:print('CHECK nonzero lower transitions',flush=True)
  if mode!='first'and r[-1]!='0':print('CHECK lower survivor',flush=True)
 print('CLOSED' if all('SAT 'not in (folder/f'{a}-{b}-{c}-B{j}-low.log').read_text() for j in range(1+budget//2)) else'MUST CHECK',z,mass,flush=True)
print('FINISHED ALL_ORBITS',filter,flush=True)
