from pathlib import Path
import sys
R=Path(__file__).resolve().parent
FROZEN=R.parent/'after_resume'
sys.path.insert(0,str(FROZEN))
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations,product,permutations
from collections import Counter,defaultdict
P=R
Smat=data0()[0]
S=list(zip(*Smat));B=ref(S)[0];V=[tuple(x[i] for i in B) for x in S]
def bits(x):
 while x:
  q=x&-x;x-=q;yield q.bit_length()-1
def mask(x):return sum(1<<i for i in x)
def dot(x,y):return sumq(mul(a,b)for a,b in zip(x,y)if a!=O and b!=O)
def add(x,y):return tuple(sumq((a,b))for a,b in zip(x,y))
def diff(x,y):return tuple(sub(a,b)for a,b in zip(x,y))
def scale(x,z):return tuple(mul(a,z)for a in x)
def val(x):return float(x[0])+float(x[1])*((1+5**.5)/2)
I=(Q(1),Q(0))
def normalized(v):
 d=next(x for x in v if x!=O)
 return scale(v,div(I,d))
