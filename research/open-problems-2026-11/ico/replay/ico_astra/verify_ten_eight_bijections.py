"""Cold audit of actual 11-slot bijections; no use of the color-refinement algorithm that discovered them. Confirm native circuit signs up to permissible per-triangle orientation reversal and ranks on every one of 2048 subsets. Used for transferring actual native obstructions only, never for assuming lift symmetry."""
from ten_eight_all_ledger import *
def run():
 G=json.load((P/'degree3_isomorphic.json').open());L={d:json.load(gzip.open(P/f'deg3_e{d}_native.gz','rt'))for d in(2,3,4)};keys={(d,int(i))for d,x in L.items()for i in x};seen=set();hist=Counter()
 for g in G:
  old=None
  for d,i,pm in g:
   assert sorted(pm)==list(range(11))and set(pm[:2])=={0,1}and (d,i)not in seen;seen.add((d,i))
   [line]=L[d][str(i)];m,info,sw,slots,pr,signs=line;N=int(info.split()[1]);C=list(map(int,info.split()[2:2+N]));si=list(map(int,signs.split()));H=list(map(int,pr.split()));V=H[:11];rk=H[11:];assert m==(1<<11)-1;subs=[0]*2048;nat=[0]*2048
   for x in range(1,2048):
    k=(x&-x).bit_length()-1;subs[x]=subs[x^(1<<k)]|1<<V[k];nat[x]=nat[x^(1<<k)]|1<<pm[k]
   Q=[-1]*2048
   for x in range(2048):Q[nat[x]]=rk[subs[x]]
   fac={}
   for ix,(c,s)in enumerate(zip(C,si)):
    a=nat[c]
    if c.bit_count()==4:assert s==0;fac[a]=None
    else:
     assert c.bit_count()==3;assert rk[subs[c]]==2;pl=sum(1<<k for k in range(11)if rk[subs[c|1<<k]]==2);s2=2047&~(pl|s);assert s2 and s and not(s&pl);fac[a]=frozenset((nat[s],nat[s2]))
   out=(Q,fac)
   if old is None:old=out
   else:assert old==out
  hist[len(old[1])]+=1
 assert keys==seen and len(G)==268;print('PASS exact source slot bijections checked for',len(keys),'records in',len(G),'classes, each positive source circuit, mandatory unordered physical sign halves and all 2048 ranks, no geometric symmetry assumed. Source-size class histogram',dict(sorted(hist.items())),flush=True)
if __name__=='__main__':run()
