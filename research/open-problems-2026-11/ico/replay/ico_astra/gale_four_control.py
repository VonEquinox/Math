'''Actual four projective quotient lines, with arbitrary cross ratio x>1 and same target controls as before.'''
from pathlib import Path
from itertools import combinations
from gale_cyclic_control import make
from gale_four_features import features,rank
def go(k):
 P,C,J=make(k);n=len(P);a=5 if k==0 else 7;b=10-a;w=[(2,0),(a-2,0),(0,b),(1,0)];C=sorted(C,key=lambda c:(c.bit_count(),c));K=[list(range(0,2)),list(range(2,a)),list(range(a,a+b)),[10]];pairs=[(i,j)for g in K for i,j in combinations(g,2)];nm=f'fourltest_{k}';raw=Path(f'/tmp/ico_control{k}.dat').read_text().splitlines();h=3+int(raw[2]);raw=raw[:h]+['1',f'{nm} {len(C)} '+' '.join(map(str,C))+' 0',str(len(pairs))+' '+' '.join(str(z)for p in pairs for z in p)];Path(f'/tmp/ico_4control{k}.dat').write_text('\n'.join(raw)+'\n')
 feat=features(w,0,C);rk=rank(feat,1000000009);Path(f'/tmp/ico_fourfeatures{n}.dat').write_text('1\n'+f'{nm} {len(C)} {rk} '+' '.join(str(x)for l in feat for x in l)+'\n')
if __name__=='__main__':
 for k in range(3):go(k)
