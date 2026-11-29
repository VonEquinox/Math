"""A transparent combination of published per-dictionary filters. Supports with equal true mirror scales or even an honest one-mirror equivariant lift are NOT eliminated merely for this. Only independently witnessed Hall contradictions are added to the pre-existing native/geometry union."""
from verify_eight_medial_union import go,h
from collections import Counter
def main():
 A=go();S=set(range(151197));C={};N={};M=set();F=set();G=set()
 for l in(h/'eight_reduced_30.dat').open():
  v=l.split();N[int(v[0])]=int(v[4])
 for l in(h/'eight_mirror_capacity.dat').open():
  i,s,ng,o=map(int,l.split());C[i]=s
  if s==1:M.add(i)
  if s!=2:G.add(i)
 assert set(C)==S and len(M)==25127 and len(G)==128081
 # Every contributing mirror mask has an independently checked pure-integer demand inequality for each geometrically possible mirror choice.
 assert 'PASS no-flow verification of all 25,127'in(h/'eight_mirror_hall_independent.log').read_text()
 for l in(h/'eight_captured_fold.dat').open():
  q=list(map(int,l.split()));i,n,t=q[:3];assert len(q)==3+2*n
  if n:F.add(i)
 assert len(F)==27617 and F<=G;B=A|M;left=S-B
 print('PASS union with independent true mirror-Hall exclusions: old-and-native count',len(A),'of mirror25127 already in it',len(M&A),'new distinct mirror exclusions',len(M-A),'all distinct exclusions',len(B),'remaining',len(left))
 print('unresolved by N',sorted(Counter(N[i]for i in left).items()))
 print('among remaining only, forced one-or-more dense true directed mirrors',len(left&G),'forced genuine FULL one-mirror equivariant transfer to 20x17/width9 (NOT excluded)',len(left&F),'latter by N',sorted(Counter(N[i]for i in left&F).items()));return B
if __name__=='__main__':main()
