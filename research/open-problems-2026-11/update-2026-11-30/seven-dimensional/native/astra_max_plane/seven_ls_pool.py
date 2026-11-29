from seven_small_search import per,R
from itertools import product
from collections import Counter
def main():
 f=(R/'seven_augmented_orbits.tsv').open();next(f);out=(R/'seven_ls_pool.tsv').open('w');n=0
 for l in f:
  den,s,size,w=l.rstrip().split('\t');den=int(den);a=tuple(map(int,s.split()));M=Counter({0:1})
  for z in a:M+=Counter({u+z:c for u,c in M.items()})
  if M[den]//2<32 and int(w)<5000:continue
  for v in per(a):
   vals=[0]
   for z in v[:7]:vals+=[u+z for u in vals]
   X=sum(1<<s for s,h in enumerate(vals) if h==den);print(X%(1<<64),X>>64,den,*v,file=out);n+=1
 print(n)
if __name__=='__main__':main()
