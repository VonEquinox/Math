from pathlib import Path
p=Path(__file__).resolve().parent
a=(p/'pair_one_pure_mitm.cpp').read_text().replace('{-1,0,0,1,1}','{1,0,0,0,0}').replace('pes.size()==4&&ord[k][n]%4==0);ord[k][n]/=4','pes.size()==24&&ord[k][n]%24==0);ord[k][n]/=24').replace('e[0]==e[3]&&e[1]==e[2]+1','e[0]+3==e[3]&&e[1]+2==e[2]');(p/'fixed_cut_one_mitm.cpp').write_text(a)
a=(p/'prep_one_pure.py').read_text().replace('pair-one-orbits.txt','only-cross-h1-orbits.txt').replace('pair-one-pure-mitm.in','fixed-cut-one.in').replace('1,0,-1,0,0,1,1','1,0,1,0,0,0,0');exec(a)
a=(p/'pair_pure_upper.cpp').read_text().replace('census.size()==53','census.size()==25').replace('T=27','T=26').replace('normal[q]+=11*pointW[s][q]','normal[q]+=(11-(bool(s&1)!=bool(s&4)))*pointW[s][q]');(p/'fixed_cut_one_upper.cpp').write_text(a)
