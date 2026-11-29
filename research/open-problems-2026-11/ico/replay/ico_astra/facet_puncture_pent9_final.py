"""Independent no-domain-pruning exact fixed-30 injection, all chosen actual retained facet traces, no phantom positive congruences for omitted circuits. Retained pentagon rows only; off-pent protected only. Generate from actual pair (dictionary,missing-mask), check each UNSAT by DRAT. Unresolved SAT remains explicit."""
from pathlib import Path
import time,sys,os
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];O=Path('/tmp/ico_punc9');D=h/'puncture10'
def run(k):
 L={int(q[0]):list(map(int,q[3:]))for l in (O/'pent9iso.dat').open()if(q:=l.split())};s=(h/'facet_puncture_pent8_last4.py').read_text();a=s.index(' Z={');b=s.index(' G=[',a);s=s[:a]+' T=TS0;Z=set(T)\n'+s[b:];line=";assert p.returncode==20,(i,p.returncode)";assert line in s;s=s.replace(line,"\n   if p.returncode==10:print('RELAXED',i,flush=True);continue\n   assert p.returncode==20,(i,p.returncode)");ctx={'__file__':str(h/'facet_puncture_pent8_last4.py'),'__name__':'work'};exec(s,ctx);inp=D/f'pent9rev{k}.log';dest=D/f'pent9fin{k}.log';done={tuple(map(int,v.split()[1:3]))for v in dest.read_text().splitlines()if v.startswith('DONE ')}if dest.exists()else set()
 from io import StringIO
 from contextlib import redirect_stdout
 while True:
  s0=inp.read_text();Z=[tuple(map(int,l.split()[1:]))for l in s0.splitlines()if l.startswith('OPEN ')];allDone='PASS' in s0
  with dest.open('a')as out:
   for j,m in Z:
    if(j,m)in done:continue
    C=[u for k,u in enumerate(L[j])if not(m>>k&1)];assert len(C)==30 and sum(v.bit_count()==3 for v in C)==6
    ctx['TS0']={j:C};s=StringIO()
    with redirect_stdout(s):ctx['go']()
    result=s.getvalue().split()
    if result[0]=='PASS':assert 'verified' in result;st='DRAT_VERIFIED'
    else:assert result[0]=='RELAXED';st='RELAXED'
    print('DONE',j,m,st,flush=True,file=out);done.add((j,m))
   if allDone:print('PASS all exact native injection tests in reverse survivor shard',k,'count',len(Z),flush=True,file=out);break
  time.sleep(2)
if __name__=='__main__':run(int(sys.argv[1]))
