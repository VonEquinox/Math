from pathlib import Path
import subprocess,sys
p=Path('h5slots');J=[]
for l in(p/'jobs.txt').read_text().splitlines():
 w,B,a,c,e=map(int,l.split());n=f'b{B}-a{a}w{w}c{c}e{e}';q=p/(n+'.in');total=int(q.open().readline().split()[-1])
 if w in set(map(int,sys.argv[1:])):J.append((total,n,q))
for total,n,q in sorted(J):
 out=p/(n+'-complete.log')
 with out.open('w')as o:r=subprocess.run(['./pair_boundary_unrestricted_low',str(q)],stdout=o)
 print(n,r.returncode,out.read_text().splitlines()[-1:],flush=True)
 if r.returncode:exit(r.returncode)
