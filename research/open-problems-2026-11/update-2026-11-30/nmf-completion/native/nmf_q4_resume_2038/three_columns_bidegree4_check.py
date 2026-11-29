#!/usr/bin/env python3
"""Exact sparse implementation of the fixed-left-support 3-column arithmetic.
Each row uses at most two labels and each label is allowed in at most four rows.
Usage: as three_columns_fixed_labels_check.py; no solver, all sample checks exact.
"""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from three_columns_fixed_labels_check import Gate,phi,TRACK,P
import json,sys
class S(Gate):
 def constant(self,coords):
  # Deliberately clone the fixed serving endpoint: singleton pin + one guard.
  j=self.label(coords);self.row((j,),coords);return j
 def one_track(self,kind,s):
  p=TRACK[kind];k=self.label(p(s)if s is not None else None)
  H=self.constant(p(0));self.row((H,k),p(F(1,2)))
  return k
 def __init__(self,P0,witness=None):
  self.M=[];self.S=[];self.V=[];self.A={};v=[F(x)for x in witness] if witness is not None else [None]*P0['n']
  if witness is not None:
   assert len(v)==P0['n'] and all(F(1,2)<=x<=2 for x in v)
   assert all(v[i]==1 for i in P0.get('one',[]))
   assert all(v[i]+v[j]==v[k]for i,j,k in P0.get('sum',[]))
   assert all(v[i]*v[j]==1 for i,j in P0.get('prod1',[]))
  last=[self.track('X',s)for s in v]
  def copy(i):
   s=v[i];c=self.one_track('C',s);x=self.one_track('X',s);self.row((last[i],c),P);self.row((x,c),P);last[i]=x;return x
  for i in P0.get('one',[]):self.row((copy(i),),TRACK['X'](1))
  for I in P0.get('sum',[]):
   self.x=[copy(i)for i in I];self.add(0,1,2,[v[i]for i in I])
  for I in P0.get('prod1',[]):
   self.x=[copy(i)for i in I];self.inv(0,1,[v[i]for i in I])
  self.degrees=Counter(k for s in self.S for k in s);assert max(self.degrees.values(),default=0)<=4
def main():
 if len(sys.argv)>1:
  P=json.loads(Path(sys.argv[1]).read_text());v=json.loads(Path(sys.argv[2]).read_text())if len(sys.argv)>2 else None;g=S(P,v);d=g.rows()
  if v is not None:d['witness']=g.verify()
  print(json.dumps(d,ensure_ascii=False,indent=1));return
 I=dict(n=4,one=[1]*11,sum=[[0,1,2]]*7+[[0,0,1]]*4,prod1=[[0,3]]*5+[[1,1]]*4)
 g=S(I,['1/2','1','3/2','2']);g.verify();assert g.rows()==S(I).rows()
 print('PASS full rational factors, repeated variables and alias within same gate;',len(g.M),'x3, labels',len(g.V),'max support sizes',max(map(len,g.S)),max(g.degrees.values()),'degree distribution',sorted(Counter(g.degrees.values()).items()))
if __name__=='__main__':main()
