#!/usr/bin/env python3
"""Complete source-first replay. No Python packages, solver, external service or precomputed case/geometry file is required."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
import sys,os,argparse
p=Path(__file__).resolve().parent;proof=p/'proof';bb=p/'bin';bb.mkdir(exist_ok=True);(p/'data').mkdir(exist_ok=True);s=argparse.ArgumentParser();s.add_argument('--jobs',type=int,default=3);s.add_argument('--skip-compile',action='store_true');s.add_argument('--resume',action='store_true',help='Reuse only generated per-case certificate records from an earlier run in this checkout.');opt=s.parse_args();assert 1<=opt.jobs<=16
if not opt.resume:
 assert not any(f.is_file()for f in proof.glob('cert*/*.json')),'For a fresh proof use a new source checkout. Existing generated certificates require explicit --resume.'
def do(cmd,where=None):
 if where is None:run(cmd,cwd=p,check=True)
 else:
  with Path(where).open('w')as f:run(cmd,cwd=p,check=True,stdout=f)
def prog(name,*a,out=None):
 do([sys.executable,'-B',str(proof/name),*map(str,a)],out)
if not opt.skip_compile:
 comps=[(p/'src'/'maximal_real.cpp','real'),(p/'src'/'high.cpp','high'),(p/'src'/'low.cpp','low'),(proof/'shape_audit.cpp','shape_audit')]
 def build(t):do([os.getenv('CXX','g++'),'-O3','-std=c++17',str(t[0]),'-o',str(bb/t[1])])
 with ThreadPoolExecutor(max_workers=min(3,opt.jobs))as ex:list(ex.map(build,comps))
do([str(bb/'real'),'6'],p/'data'/'real_orbits6.tsv');prog('check_real_catalogue.py',out=proof/'real-catalogue-check.log');prog('upper28.py',out=proof/'upper28.log');prog('verify_original_walsh.py',out=proof/'original11.log');prog('catalog.py',out=proof/'catalog.log')
def file(name):return proof/name
def part(t):
 if t=='control':prog('positive.py',out=file('positive.log'))
 elif t=='outer':prog('outer_audit.py',out=file('outer-independent.log'))
 else:prog('run.py',t,out=file(f'full-h{t}.log'))
 print('PASS',t,flush=True)
with ThreadPoolExecutor(max_workers=opt.jobs)as ex:list(ex.map(part,['control','outer',2,3,4,1,0,5,6,7,8,9,10,11,12]))
prog('audit.py',out=proof/'FINAL.log');print((proof/'FINAL.log').read_text(),end='')
