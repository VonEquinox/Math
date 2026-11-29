"""Run a set of independent labelled exact completions; a YES from the raw 127-point tier gives its true oriented equations, OPEN is retained. Symmetry only reorders the search. Bins can comprise more than one original unordered normal per fixed Walsh signature."""
from pathlib import Path
from seven19_packed_chain_input import make
import json,subprocess,sys,tempfile,os,time,re

def run(source,table,exe,od,order,limit,only=None):
 S=Path(source);O=Path(od);O.mkdir(exist_ok=True,parents=True);ids=json.loads((S/'ids').read_text());tests=list(ids)
 if only:tests=json.loads(Path(only).read_text())
 with tempfile.TemporaryDirectory()as t:
  fi=Path(t)/'one.bin'
  for i in tests:
   row=ids.index(i);ans=O/f'{i}.json';ann=0
   if ans.exists()and json.loads(ans.read_text())['st']=='NO':continue
   for d in ('cases','long','last'):
    z=S/d/f'case{row:04d}.json'
    if z.exists()and json.loads(z.read_text())['st']=='NO':ann=1;break
   if ann:continue
   try:make(S/'deep.json',i,order,fi,table,ids=ids,multi=True)
   except (ValueError,AssertionError)as A:print('geometry unresolved',i,type(A).__name__,str(A),flush=True);continue
   v=subprocess.check_output([exe,fi,'40000000',str(limit),'bin'],text=True,env={k:v for k,v in os.environ.items()if k!='SEVEN_CHAIN_STOP'});z=v.splitlines()[-1].split();assert z[1]in ('YES','NO','OPEN');d={'st':z[1],'order':order,'raw':v};ans.write_text(json.dumps(d,separators=(',',':')));print('STRICT NATIVE',i,v.strip(),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
