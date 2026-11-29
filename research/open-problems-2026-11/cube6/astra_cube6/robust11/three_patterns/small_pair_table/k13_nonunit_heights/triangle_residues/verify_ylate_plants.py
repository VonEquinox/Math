from pathlib import Path
p=Path(__file__).resolve().parent;rr=[]
def rows(a,n):
 if len(a)==6:rr.append(a+(1-n,));return
 for i in range(n+1):rows(a+(1-i,),n-i)
rows((),5)
for i,k,h in ((4,6,2),(5,8,5),(0,20,20)):
 lines=(p/f'ylate-signed-plant{i}.log').read_text().splitlines();a=lines[-1].split();assert a[:8]==['SIGNED_POTENTIAL',f'plant{i}','tier','-1','mode','1','verdict','YES'];c=0
 for l in lines:
  if not l.startswith('TRUE'):continue
  c+=1;mask=int(l.split('marked ')[1].split()[0]);A=[rr[int(t)]for t in l.split('ids ')[1].split()];assert len(A)==sum(map(int,(p/f'plant{i}.jobs').read_text().split()[3:]))
  for s in range(128):
   v=sum(sum(a for j,a in enumerate(r)if s>>j&1)==1 for r in A);assert (v==0 if s in(0,127)else v==h if s in(mask,127^mask)else v==k if min(s.bit_count(),(127^s).bit_count())==1 else v>=k)
 assert c;print('PASS direction-free pair incidence recovered from B only recovered real witness',i,k,h,'genuine decks',c,'full128 independently multiplied')
