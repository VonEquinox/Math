"""Begin the next strict true-width11 equality case: 19-point auxiliary hull with seven native vertices, 23 original crossings in twelve sources after the new nested bound. Generate graph candidates ONLY; no physical conclusion from a remaining graph until exact real coordinates and capacities checked."""
from pathlib import Path
import subprocess,sys,tempfile
h=Path(__file__).resolve().parent;out=h/'original19_seven_native';out.mkdir(exist_ok=True)
def go(p):
 s=(h/'original18_six_native/patterns.cpp').read_text().replace('q=18-z-p','q=19-z-p').replace('N=18','N=19');s=s.replace('if(e>C[p+j+1])return false;','int a=min(p,j+1),b=max(p,j+1);int lim=C[p+j+1];int C3[]={0,3,6,9,12,14,16,17,18,20,22,24,24,26}; if(a==3)lim=min(lim,C3[b]);if(p+j+1==12)lim=min(lim,23);if(e>lim)return false;')
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);f=t/'go.cpp';e=t/'a';f.write_text(s);subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,'7',str(p),out/f'graphs_7_{p}.dat','1'],check=True)
if __name__=='__main__':go(int(sys.argv[1]))
