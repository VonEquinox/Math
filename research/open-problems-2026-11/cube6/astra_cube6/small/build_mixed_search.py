"""Patch only the mathematical constructor of our exact original-row checker, to
allow different global signature types in one local-trace slot group. The total
per-layer capacity is an UPPER bound here, unlike a homogeneous signature case.
"""
from pathlib import Path
P=Path(__file__).resolve().parent;s=(P/'sig_search.cpp').read_text();stem='for(int a=1;a<=3;a++)layerSum[a]+=need[t]*sz(AS[groups[t][0]]&layer[a]);';assert s.count(stem)==1
s=s.replace(stem,'for(int a=1;a<=3;a++){int mx=0;for(int j:groups[t])mx=max(mx,sz(AS[j]&layer[a]));layerSum[a]+=need[t]*mx;}')
s=s.replace('  T=rows.size();','''  // Exact deficit budget 60M-147K in this six-cube. Value groups can mix weights.
  for(int b=0;b<60;b++){vector<int> z;for(int j=0;j<n;j++){int w=10*sz(AS[ids[j]]&layer[1])+2*sz(AS[ids[j]]&layer[2])+sz(AS[ids[j]]&layer[3]);if(w<=b)z.push_back(j);}
   int hi=(60*M-147*K)/(60-b);if(hi<h&&!z.empty())add(z,0,hi);}
  T=rows.size();''');(P/'mixed_search.cpp').write_text(s)
