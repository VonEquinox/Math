"""Normalized ten actual projective directions, rank-three quotient on original shore after ONE TRIANGULAR FACET omitted. The 5D cap condition is exactly z+pq>=11 in the ten-source model. At least 31 positive circuits with at least 8 genuine protected failures. Never impose the unpunctured nested 19-source contact bound.
"""
from ten_zero_perturb_independent import pair_damage
from itertools import product
from functools import lru_cache
from pathlib import Path
import subprocess,tempfile
h=Path(__file__).resolve().parent;D=h/'puncture10'
def profiles(t0,N):
 res=set()
 for a,b,c in product(range(16),range(8),range(3)):
  if 3*a+6*b+10*c>45:continue
  for w4,w5 in product(range(b,2*b+1),range(c,5*c+1)):
   t=a+w4+w5
   if t<t0 or 2*N+5*a+4*w4+3*w5>100:continue
   dmg=min(pair_damage((a,b,c),(x,y))for x,y in product(range(a+1),range(b+1)))
   if 2*N+5*a+4*w4+3*w5+dmg<=100:res.add((a,b,c,w4,w5))
 return res
if __name__=='__main__':
 assert profiles(8,31)=={(0,0,2,0,8),(0,2,1,3,5),(1,1,1,2,5)},profiles(8,31);assert not profiles(9,31) and not profiles(8,32)
 print('PASS ten different true original-shore transverse directions, deleting one triangular facet: exactly 31 total positive circuits and exactly 8 short (all true protected failures); only positive-plane profiles 5+5(total8); 5+4+4(5+3 across fours); 5+4+3(5+2+1).',flush=True)
 s=(h/'ten_zero_final_shapes.cpp').read_text().replace('if(h<10)','if(h<9)').replace('if(N>=30)','if(N>=32)');a=s.index('int id=0;for(auto*P:{&A,&B})');s=s[:a]+'''set<S>C;vector<V>v;for(int j=0;j<5;j++)v.push_back({j,1,0});for(int j=0;j<5;j++)v.push_back({j,0,1});C.insert(physical(v));'''+s[a:].replace('for(auto*P:{&A,&B})','for(auto*P:{&A,&B,&C})').replace('int tag=P==&A?1:2','int tag=P==&A?1:P==&B?2:3');s=s.replace('h>=10','h>=8+1(fakezero)').replace('potentially >=30','potentially >=31 plus fake zero').replace(' max N incl zero ',' max N incl fake zero ')
 with tempfile.TemporaryDirectory()as td:
  p=Path(td)/'run.cpp';e=Path(td)/'run';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e,D/'facet10_shapes12.dat'],check=True)
