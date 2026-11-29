"""Solve full native target by unrestricted Young-stabilizer refinements, one chosen label order per cut graph."""
import sys,itertools,subprocess,concurrent.futures,os
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent;out=p/sys.argv[1];out.mkdir(exist_ok=True);npool=int(sys.argv[2]);cap=int(sys.argv[3]);want=set(map(int,sys.argv[4:]));raw=(p/'g914.dat').read_text().splitlines(True);body=''.join(raw[2:]);vv=np.array([v for v in range(1,128)if v.bit_count()<=3]);sz=np.bitwise_count(vv).astype(int);pmap=[]
for m in range(128):
 key=vv&m|(sz<<7);pmap.append(np.stack([key==k for k in set(key)]).astype(np.int16))
per=list(itertools.permutations(range(7)));prefix=np.array([[sum(1<<j for j in v[:i])for i in range(1,7)]for v in per])
rows=[]
for l in open(p/'six10.graphs'):
 g,m,e,_,_,*D=map(int,l.split())
 if e not in want:continue
 sc=np.array([sum((v@D)**2/v.sum(1))for v in pmap]);gsc=np.round(sc[prefix],8);j=np.lexsort(tuple(-gsc[:,k]for k in range(5,-1,-1)))[0];order=per[j]
 dat=out/f'g{g}.dat';dat.write_text(' '.join(map(str,[g,e,25-e,1946,*order]))+'\n'+' '.join(map(str,D))+'\n'+body);rows.append((g,e))
def go(row):
 g,e=row;log=out/('g%d.log'%g)
 with log.open('w')as f:subprocess.run([p/'chain2',out/f'g{g}.dat','6',str(cap),'-'],cwd=p,stdout=f,check=True)
 a=log.read_text();print(g,e,'WITNESS' if 'WITNESS'in a else 'EMPTY' if 'cap-open 0 buckets 0'in a else 'OPEN',a.splitlines()[-1],flush=True)
with concurrent.futures.ThreadPoolExecutor(npool)as ex:list(ex.map(go,rows))
