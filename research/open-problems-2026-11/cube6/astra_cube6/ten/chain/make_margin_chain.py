"""Add the proven seven-singleton mass bound to the native geometry solver."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/(sys.argv[2]if len(sys.argv)>2 else "indexed.cpp")).read_text()
a="void run(int l,Nec const&sel){if(win)return;"
b='''long long marginPrunes=0;
void run(int l,Nec const&sel){if(win)return;
 if(l==0){int ns=2*p-70,bad=0;for(auto[j,n]:sel){auto&a=A[L[0].b[j].atoms[0]];ns+=n*count(a.a.begin(),a.a.end(),1);bad+=n*(a.w!=60);}
  if(ns>(bad?0:1)){marginPrunes++;return;}}'''
assert s.count(a)==1
s=s.replace(a,b).replace('" parity-cap-prunes "<<parStopped','" singleton-prunes "<<marginPrunes<<" parity-cap-prunes "<<parStopped')
Path(sys.argv[1]).write_text(s)

