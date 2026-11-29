from pathlib import Path
p=Path(__file__).resolve().parent;q=p.parent/'pair_unified_low.cpp'
s=q.read_text().replace('int Hh,C32','bool refOK=false;int refNative[128];int Hh,C32',1).replace('int main(int ac,char**av){assert(ac==2);','int main(int ac,char**av){assert(ac==2||ac==3);if(ac==3){ifstream planted(av[2]);for(int&j:refNative)planted>>j;assert(planted);refOK=true;}')
s=s.replace('assert(v==3?y==Hh:y>=11);','if(refOK)assert(y==refNative[v]);else assert(v==3?y==Hh:y>=11);')
(p.parent/'pair_unified_low_checked.cpp').write_text(s)
