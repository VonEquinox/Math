from seven_round_search_many import go
from pathlib import Path
import sys,random
n=sys.argv[1];tm=int(sys.argv[2]);atoms=sys.argv[3:]
for token in atoms:
 j,k=map(int,token.split(':'));go(n,j,j,k,tm,k,3)
