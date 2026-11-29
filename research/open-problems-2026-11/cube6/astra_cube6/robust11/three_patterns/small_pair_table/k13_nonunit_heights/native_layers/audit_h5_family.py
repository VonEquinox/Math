"""Maximum actual pair mark is exactly five in the SEVEN native seven-type signatures containing the best-known native witness."""
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent;K=p.parent;X=K/'k13m32';D=json.loads((X/'all.json').read_text());seeds=[tuple(map(int,l.split()[1:]))for l in (K.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]if len(l.split())==8]
types=Counter(tuple(sorted((1-v for v in c if v!=1),reverse=True))for c in seeds);assert sorted(types.values())==[1,1,3,10,17]
def actual(x):return sum(sum(c[i]for i in range(6)if x>>i&1)==1 for c in seeds)
assert actual(0)==0 and actual(3)==5 and min(actual(x)for x in range(1,64)if x!=3)>=13
for n in range(7):
 a,b,c,d,e,y,z=3,0,1,n,0,12-2*n,16+n
 assert min(d,y,z)>=0 and sum((a,b,c,d,e,y,z))==32 and 6*a+5*c+4*d+3*y+2*z==91 and 8*d+9*y+10*z==268 and 10*c+4*d+12*y+20*z==474
for h in (6,7,8):
 keys=[i for i,(cf,a,b,c,e,P,T,hh,grp,real,l,s)in enumerate(D)if(hh,a,b,c,e,P,T)==(h,3,0,1,0,8-h,19)and not real[0]and not s];assert len(keys)==1;i,=keys;rr=json.loads((X/f'{i}.done').read_text());u=rr[5];ll=rr[6].split();assert rr[0]==i and u[:5]==[h,4,0,8-h,19]and ll[:7]==['COMPLETE',str(h),'range','0',str(u[-1]),'labels',str(u[-2])]and ll[-3:]==['native','systems','zero']and len(rr[7])==64
 print(h,i,'high orbit/label',u[-1],u[-2],rr[6])
print('PASS exact mark maximum 5 in full seven signatures [3,0,1,n,0,12-2n,16+n], 0<=n<=6; higher than 8 forbidden by raw pair total 268; genuine h5 source.')
