from pathlib import Path
p=Path(__file__).resolve().parent;rr=[]
def rows(a,n):
 if len(a)==6:rr.append(a+(1-n,));return
 for i in range(n+1):rows(a+(1-i,),n-i)
rows((),5)
for ix,k,h,co in ((4,6,2,(0,0,0,0,3,6,6)),(5,8,5,(0,1,1,2,1,4,11)),(6,13,3,(1,1,0,0,4,12,14))):
 lines=(p/f'ownergeneral-positive{k}.log').read_text().splitlines();l=lines[-1].split();assert l[:4]==['COMPLETE',f'plant{ix}','YES','P']and int(l[l.index('exact-high')+1])>0
 witness=[w for w in lines if w.startswith('TRUE')];assert len(witness)>0
 types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
 for w in witness:
  q=int(w.split('marked ')[1].split()[0]);A=[rr[int(x)]for x in w.split('ids ')[1].split()];ty=[tuple(sorted((1-v for v in a if v!=1),reverse=True))for a in A];assert tuple(ty.count(v)for v in types)==co
  for s in range(128):
   n=sum(sum(c for i,c in enumerate(a)if s>>i&1)==1 for a in A);assert(n==0 if s in(0,127)else n==h if s in(q,127^q)else n==k if min(s.bit_count(),(127^s).bit_count())==1 else n>=k)
 print('PASS ownergeneral recovered real witness',len(witness),'decks',k,h,'same genuine high types',co,'all 128 inputs')
