"""Row puncture, 6D×10 true slots, nine projective directions and no zero (therefore one same/opposite repeated ray), deleting triangle. All ≥4 geometric triples plus at least one native rich-line intersection. Separate exact disjoint-rich-line 5+4 case is added without the native intersection assumption. No ordinary P-only projection-width bound used."""
from pathlib import Path
from itertools import combinations
import sys,subprocess,tempfile
h=Path(__file__).resolve().parent;D=h/'puncture10';N=h/'nine_intersect';O=Path('/tmp/ico_punc9');O.mkdir(exist_ok=True)
def prep():
 s=(h/'nine_native_intersection_extensions.cpp').read_text().replace('zeros<6','zeros<4||zeros>5');p=O/'old.cpp';p.write_text(s);e=O/'old';subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e,N/'eight_all.dat',O/'extra45.dat'],check=True)
def scan(k,step=4):
 s=(h/'nine_zero_native_independent.cpp').read_text().replace('assert(ac==5)','assert(ac==6)').replace('int old,nz,deg,','ofstream save(av[5]);int old,nz,deg,').replace('int h=1+mix+','int h=mix+').replace('if(h<10)','if(h<8)').replace('11-a-b+a*b<12','10-a-b+a*b<11').replace('if(n>=30)overflow++;','if(n>=31){overflow++;save<<old<<" "<<hash<<" "<<s<<" "<<p<<" "<<mix<<" "<<h<<" "<<n<<"\\n";}').replace('vertices incl zero','vertices (no fake zero)').replace('cases reaching 30','cases reaching 31');p=O/f'g{k}.cpp';p.write_text(s);e=O/f's{k}';subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True)
 if k<4:ext=N/'all_extensions.dat';base=N/'eight_all.dat'
 else:ext=O/'extra45.dat';base=N/'eight_all.dat'
 subprocess.run([e,base,ext,str(k%4),str(step),O/f'surv{k}.dat'],check=True)
def disjoint():
 q=[(i,1,0)for i in range(5)]+[(i,0,1)for i in range(4)];dt=lambda a,b,c:sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])for i in range(3));ss=lambda t:(t>0)-(t<0);A=[ss(dt(*(q[i]for i in p)))for p in combinations(range(8),3)];aa=[ss(dt(q[i],q[j],q[8]))for i,j in combinations(range(8),2)];(O/'base54').write_text('0 0 0 0 '+' '.join(map(str,A))+'\n');(O/'ext54').write_text('0 '+str(sum((v+1)*3**i for i,v in enumerate(aa)))+' 14 0\n');subprocess.run([O/'s0',O/'base54',O/'ext54','0','1',O/'surv54.dat'],check=True)
if __name__=='__main__':
 if sys.argv[1]=='prep':prep()
 elif sys.argv[1]=='54':disjoint()
 else:scan(int(sys.argv[1]))
