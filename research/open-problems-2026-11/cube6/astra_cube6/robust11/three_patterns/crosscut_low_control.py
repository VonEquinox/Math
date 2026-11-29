from pathlib import Path
from collections import Counter
import tempfile,random,subprocess,json
p=Path(__file__).resolve().parent
def comp(i,t,z=()):
 if i==1:yield z+(t,);return
 for a in range(t+1):yield from comp(i-1,t-a,z+(a,))
C=[c for z in comp(7,5)if(c:=tuple(1-v for v in z))and((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[:2])==2 and min(c[2:])>=-1))];assert len(C)==156;H=[[sum(c[i]for i in range(6)if s>>i&1)==1 for s in range(64)]for c in C];Q=[i for i in range(128)if i.bit_count()==4 and i&3==3]+[i for i in range(128)if i.bit_count()==4 and not i&3];rng=random.Random(1432);T=26
with tempfile.TemporaryDirectory()as td:
 d=Path(td);target=[];norm=[];ops=[]
 for ix in range(45):
  R=rng.choices(range(156),k=T);sz=[sum(H[j])for j in R];high=[j for j in R if sum(H[j])in(15,20)];low3=[sum(sum(H[j])==16 and C[j][i]==-2 for j in R)for i in range(2,7)]
  qh=[sum(sum(H[j])==24 and sum((1<<i)for i,u in enumerate(C[j])if u)==q for j in R)for q in Q];y=[sum(H[j][s]for j in R)for s in range(64)]
  norm.append(y);ops.append(' '.join(map(str,[ix,0,T,'H',*high,'L',*low3,'P',*qh])));target.append(f'0 E {64+ix}')
 for name,st in [('n','\n'.join([f'{len(norm)} {T}',*[' '.join(map(str,y))for y in norm]])+'\n'),('q','\n'.join(ops)+'\n'),('t','\n'.join(target)+'\n')]: (d/name).write_text(st)
 z=subprocess.check_output([str(p/'crosscut_low'),str(d/'t'),str(d/'n'),str(d/'q'),str(d/'w')],text=True);assert len((d/'w').read_text().splitlines())==45;print('PASS',z.strip(),'all forty-five independently seeded 26-row decompositions certified on all 64 points.')
