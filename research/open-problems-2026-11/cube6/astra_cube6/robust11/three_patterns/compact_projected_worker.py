"""Safely reuse complete small witnesses; never write the expanded positive stream. The projected code confirms the exact norm template equivalence and writes complete auditable fibres for any whole-fourth match."""
from pathlib import Path
import subprocess,sys,gzip,time
p=Path(__file__).resolve().parent;di,dr,*cli=sys.argv[1:];sigdir=p/di;rawdir=p/dr
while not(sigdir/'jobs.txt').exists():time.sleep(2)
jobs=(sigdir/'jobs.txt').read_text().split()
if cli and cli[0]=='reverse':jobs=jobs[::-1]
elif cli and cli[0]=='middle':jobs=jobs[len(jobs)//2:]+jobs[:len(jobs)//2]
elif cli:jobs=cli
def ex(name):return str(p/name)
for n in jobs:
 u=n if n[0]=='h'else'f'+n
 sf=sigdir/u;rf=rawdir/u;pi=Path(str(sf)+('-compact.in'if di=='onecross_h345'else'-mitm.in'))
 if not pi.exists():continue
 inp=Path(str(sf)+'-sig.gz');logs=Path(str(sf)+'-mitm.log');logs2=Path(str(sf)+'-pcmitm.log')
 # If an active companion has not written the trailer yet, work independently under a different filename.
 reuse=inp.exists()and (str(inp).endswith('.gz'))and subprocess.run(['gzip','-t',str(inp)],capture_output=True).returncode==0
 if Path(str(sf)+'-projected.log').exists() and any(l.startswith('COMPLETE ') for l in Path(str(sf)+'-projected.log').read_text().splitlines()):continue
 pp=Path(str(sf)+'-pcsig.gz')
 if reuse and logs.exists():sup=inp;log=logs
 elif pp.exists() and logs2.exists() and subprocess.run(['gzip','-t',str(pp)],capture_output=True).returncode==0:sup=pp;log=logs2
 else:
  sup=Path(str(sf)+'-pcsig.gz');log=logs2
  with log.open('w')as f,open(sup,'wb')as out:
   z=subprocess.Popen(['gzip','-1'],stdin=subprocess.PIPE,stdout=out)
   try:subprocess.run([ex('cut_compact_mitm'),str(pi),'/dev/stdout','0','100'],stdout=subprocess.PIPE,check=False)if False else None
   finally:pass
   # Write mark stream to a FIFO file path; proof log on the ordinary process's stdout.
   import tempfile,os
   with tempfile.TemporaryDirectory()as td:
    fifo=Path(td)/'out';os.mkfifo(fifo);g=subprocess.Popen(['bash','-c','cat "$1"','x',str(fifo)],stdout=z.stdin);res=subprocess.run([ex('cut_compact_mitm'),str(pi),str(fifo),'0','100'],stdout=f);g.wait();z.stdin.close();z.wait();assert res.returncode==g.returncode==z.returncode==0
 if not log.exists():raise AssertionError(u)
 nf=Path(str(rf)+'-normal.in');mp=Path(str(sf)+'-expand.in');cn=Path(str(rf)+'-orbits.txt');outf=str(sf)+'-projected-orient.in';fib=str(sf)+'-projected-fibres.in';high=Path(str(sf)+'-projected.log')
 with high.open('w')as f:
  z=subprocess.Popen(['gzip','-dc',str(sup)],stdout=subprocess.PIPE)
  # /dev/stdin is inherited from the pipe and reopened by std::ifstream.
  res=subprocess.run([ex('cut_projected_upper_fast'),str(cn),'/dev/stdin',outf,str(nf),str(mp),fib,'53'],stdin=z.stdout,stdout=f);z.stdout.close();z.wait();assert res.returncode==z.returncode==0
 L=high.read_text().splitlines();expected=sum(int(x.split()[-1])for x in log.read_text().splitlines());assert L and L[-1].split()[:2]==['COMPLETE',str(expected)];print(u,L[-1],'source',sup.name,flush=True)

 if Path(outf).stat().st_size:
  pr=subprocess.run([sys.executable,'-B',str(p/'finish_projected_lower.py'),di,dr,u,str(sup)],check=True,capture_output=True,text=True);print(pr.stdout,flush=True)
  if (p/'FREE-PAIR-27-VERIFIED.json').exists():break
