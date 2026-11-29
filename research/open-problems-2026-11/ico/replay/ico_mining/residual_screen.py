"""Rank screens for the exact root-fold fringe, with optional non-certificate MILP exploration."""
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from construct_ico import *
here=Path(__file__).parent

def div(x,y):
 a,b=y
 norm=a*a+a*b-b*b
 assert norm
 u,v=mul(x,(a+b,-b))
 return Q(u,norm),Q(v,norm)

def matrix_rank(a):
 a=[list(row) for row in a]
 n,m=len(a),len(a[0]); lead=0
 for j in range(m):
  piv=next((i for i in range(lead,n) if a[i][j]!=O),None)
  if piv is None:continue
  a[piv],a[lead]=a[lead],a[piv]
  for i in range(lead+1,n):
   if a[i][j]==O:continue
   z=div(a[i][j],a[lead][j])
   a[i][j:]=[sub(v,mul(z,w)) for v,w in zip(a[i][j:],a[lead][j:])]
  lead+=1
 return lead

def smaller_screen():
 original=json.loads((here/'ico_exact.json').read_text())['S']
 states=json.loads((here/'reflection_fringe.json').read_text())['all']
 residual_list=[]
 tally=Counter()
 for d,B,C in states:
  if d>11:continue
  S=[[tuple(original[i][j]) for j in range(30) if C>>j&1] for i in range(32) if B>>i&1]
  r=matrix_rank(S)
  if d+r>11:tally[d,'rank']+=1;continue
  residual_list.append((d,B,C,S,r))
  tally[d,'remain']+=1
 print(sorted(tally.items()),flush=True)
 return residual_list
if __name__=='__main__':smaller_screen()
