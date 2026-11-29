from polar_fourlevel_geometry_setup import run as setup
from polar_threelevel_pencils import S
from pathlib import Path
from math import lcm
import tempfile,subprocess,sys
h=Path(__file__).resolve().parent
def main():
 setup()
 with tempfile.TemporaryDirectory(prefix='ico_pole4')as td:
  t=Path(td);ep=t/'exact';subprocess.run(['g++','-O3','-std=c++20',h/'polar_fourlevel_independent.cpp','-o',ep],check=True);sl=t/'sl';z=[]
  for j in range(32):
   a=[S[i][j]for i in range(30)];d=lcm(*(v.denominator for u in a for v in u));z.extend(str(int(q*d))for u in a for q in u)
  sl.write_text(' '.join(z));vals=[]
  for i in range(16):
   x=subprocess.run([ep,sl],input=(h/f'polar_fourlevel_data_{i}.dat').read_text(),text=True,capture_output=True,check=True);print(x.stdout.strip(),flush=True);vals.append(int(x.stdout.split()[-1]))
  assert vals==[28,32,28,30,30,32,29,32,32,32,28,32,29,30,26,28]
 print('PASS exact optimum 26 for all real exactly-four-level balanced coefficient directions. Direct thirty-height ray equality and a distinct true-feasible convex face and chamber enumeration.',flush=True)
if __name__=='__main__':main()
