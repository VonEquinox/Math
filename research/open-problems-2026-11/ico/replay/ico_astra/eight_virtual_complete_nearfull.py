"""Apply verified actual Pareto shore constraints at every virtual axis intersection. Weak orders enumerate the sign of the projected bearings with all metric ties. Different ordering/pivot/semicircle second computation; use intersection of whole exclusions, not union, for audit robustness."""
from pathlib import Path
import tempfile,subprocess
from nearfull_frozen_snapshot import now
from verify_nearfull_shore_frontier import first
h=Path(__file__).resolve().parent
def main():
 R=now();f=h/'eight_virtual_nearfull_ids.dat';f.write_text(' '.join(map(str,sorted(R)))+'\n');X=first();cond='&&'.join('(need<'+str(n)+'||'+'||'.join(f'(small>={a}&&big>={b})'for a,b in sorted(X[n]))+')'for n in X)
 s=(h/'eight_virtual_contactprofile.cpp').read_text();old='if(side[1]+exactS>=30&&cap>=req';new='int small=min(side[0],side[2]),big=max(side[0],side[2]),need=30-side[1];int two=small==2?max(min(2*big,26),min(big,30)):30;const int th[14]={0,3,6,9,12,14,16,17,18,20,22,24,24,26};int three=small==3?(big<=13?th[big]:big<=20?26:big<=27?27:min(30,big)):30;if('+cond+'&&!(cap==18&&side[1]>=6)&&!(small==3&&cap<=19)&&!(cap<=19&&30-min(exactS,min(two,three))>=8)&&need<=two&&need<=three&&side[1]+exactS>=30&&cap>=req';assert old in s;s=s.replace(old,new);(h/'eight_virtual_nearfull.cpp').write_text(s)
 with tempfile.TemporaryDirectory()as d:
  p=Path(d)/'v';subprocess.run(['g++','-O3','-std=c++17',h/'eight_virtual_nearfull.cpp','-o',p],check=True);subprocess.run([p,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',f,h/'eight_virtual_nearfull.dat'],check=True)
 chk=(h/'verify_eight_virtual_signed.py').read_text().replace('eight_virtual_signed','eight_virtual_nearfull').replace('eight_virtual_frozen_ids.dat','eight_virtual_nearfull_ids.dat');(h/'verify_eight_virtual_nearfull.py').write_text(chk);subprocess.run(['python3',h/'verify_eight_virtual_nearfull.py'],check=True)
if __name__=='__main__':main()
