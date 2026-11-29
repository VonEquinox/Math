"""Independent check of all advertised integer weights, without invoking group enumeration, LP, or any representative input."""
from check_unrestricted_counts import *
import tempfile,subprocess
CASES=[('triangle minimum',[0],[35,16,0,0,1,3,0,15,0,5],35,907),('both minimum',[0,1],[16,16,3,0,0,0,0,9,0,5],16,514),('below one',[0,1,2],[30,30,10,0,3,0,0,14,0,10],30,1028),('all',list(range(10)),[17,17,17,14,12,0,0,8,0,16],17,1300)]

def main():
 V,F=build();fields=[(3,(2,-1)),(5,(2,-1)),(3,(-1,1)),(3,(1,0)),(5,(1,0)),(3,(3,-1)),(3,(0,1)),(5,(0,1)),(3,(2,0)),(5,(2,0))];T=[];sm=[];d=[0]*10
 for cells,(_,h,s) in F.items():
  sm.append(sum(1<<j for j,x in enumerate(s) if x!=O));tt=[]
  for x in s:
   i=-1 if x==O else fields.index((len(cells),div(x,h)));tt.append(i)
   if i>=0:d[i]+=1
  T.append(tt)
 pool={(1<<30)-1}
 for q in sm:pool|={c&q for c in pool}
 H=Path(__file__).resolve().parent;prog='/tmp/ico_many_verify';subprocess.run(['g++','-O2','-std=c++17',str(H/'all_counts.cpp'),'-o',prog],check=True)
 with tempfile.TemporaryFile(mode='w+t') as f:
  f.write(f'{len(pool)} {len(sm)} {len(CASES)}\n');f.write(' '.join(map(str,sm))+'\n');
  for nam,U,w,B,bound in CASES:
   f.write(f'{bound}\n');
   for tt in T:
    for j in range(0,30,6):f.write(' '.join(str(sum(w[tt[j+l]] for l in range(6) if z>>l&1 and tt[j+l]>=0)) for z in range(64))+'\n')
  for c in pool:f.write(f'{c}\n')
  f.seek(0);subprocess.run([prog],stdin=f,check=True)
 for nam,U,w,B,bound in CASES:
  assert max(w[i] for i in U)<=B;total=sum(d[i]*w[i]*(1+(i in U)) for i in range(10));num=total-11*bound;lb=(num+B-1)//B;print(nam, 'denom',B,'weight demand',total,'single rectangle max',bound,'min#private',f'ceil({num}/{B})={lb}',flush=True)
if __name__=='__main__':main()
