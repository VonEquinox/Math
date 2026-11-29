"""Every controlled high fibre, including coincident (0,4,6) spectra with different degree-two targets, is expanded and independently solved at the original 64 points."""
from pathlib import Path
from itertools import permutations
from collections import Counter,defaultdict
import tempfile,subprocess,random
p=Path(__file__).resolve().parent
exec((p/'crosscut_low_control.py').read_text().split('with tempfile.TemporaryDirectory()')[0]);rng=random.Random(767)
Hsz=[sum(z)for z in H];G=[a+b for a in permutations((0,1))for b in permutations((2,3,4,5,6))];ID={c:i for i,c in enumerate(C)};total=0;term=0
with tempfile.TemporaryDirectory()as d:
 d=Path(d)
 for a,b in [(0,0),(0,3),(1,1),(1,4),(2,4),(3,6)]:
  n26=26;R=rng.choices([j for j,c in enumerate(C)if Hsz[j]==15],k=a)+rng.choices([j for j,c in enumerate(C)if Hsz[j]==20],k=b)+rng.choices([j for j,c in enumerate(C)if Hsz[j]in(24,16)],k=16-a-b)+rng.choices([j for j,c in enumerate(C)if Hsz[j]==32],k=10)
  kn=[];y=[]
  for k in range(7):
   g=rng.choice(G);orig=[ID[tuple(C[j][i]for i in g)]for j in R]
   for l in range(2):
    z=orig if l==0 else orig[:-10]+rng.choices([j for j,c in enumerate(C)if Hsz[j]==32],k=10)
    y.append([sum(H[j][i]for j in z)for i in range(64)])
  (d/'n').write_text('\n'.join([f'{len(y)} 26',*[' '.join(map(str,t))for t in y]])+'\n');(d/'c').write_text('N '+' '.join(map(str,[a,b,0,0,0,0,0,0,0]))+' E 0 0 0 0 0 0 0\n');(d/'m').write_text('1\n'+' '.join(map(str,[len(y),*range(len(y))]))+'\n');(d/'s').write_text('0 E 64\n')
  z=subprocess.check_output([str(p/'cut_projected_upper_fast'),str(d/'c'),str(d/'s'),str(d/'q'),str(d/'n'),str(d/'m'),str(d/'fib'),'1'],text=True)
  op=defaultdict(list)
  for line in(d/'q').read_text().splitlines():x,rest=line.split(' ',1);op[int(x)].append(rest)
  os=[];ts=[];rowid=[];obs=set()
  for line in(d/'fib').read_text().splitlines():
   ll=line.split();j=int(ll[0]);assert ll[1:4]==['0','0','raw']
   for k in map(int,ll[4:]):
    i=len(ts);ts.append(f'0 E {64+k}');rowid.append(k);os.extend(str(i)+' '+z for z in op[j])
  (d/'tl').write_text('\n'.join(ts)+'\n');(d/'ql').write_text('\n'.join(os)+'\n')
  subprocess.run([str(p/'crosscut_low'),str(d/'tl'),str(d/'n'),str(d/'ql'),str(d/'native')],check=True,stdout=subprocess.DEVNULL)
  for line in(d/'native').read_text().splitlines():obs.add(rowid[int(line.split()[0])])
  assert obs==set(range(len(y)));total+=len(y);term+=len(os)
print('PASS genuine high type (32,221): six cases,',total,'actual labelled 26-row systems including duplicate high spectra, all recovered by native low-order replay;',term,'quartic-dependent checks, not assumed true a priori.')
