from pathlib import Path
import sys
t=Path(__file__).resolve().parent
s=(t.parent/'quick_tmp.py').read_text()
def mod(x,y):
 global s
 assert s.count(x)==1;x=x;s=s.replace(x,y)
mod("p=Path(__file__).resolve().parent;sup=", "D0=Path(__file__).resolve().parent;NEW=D0/'receipts';NEW.mkdir(exist_ok=True);p=D0.parent;sup=")
mod("dest=X/f'{i}.done';yes=X/'TRUE.json'", "dest=NEW/f'{i}.done';yes=X/'TRUE.json'")
mod("if dest.exists():continue","if dest.exists() or (X/f'{i}.done').exists():continue")
mod("'/tmp/euler-strictlow-all'","'/tmp/euler-c13-lowtr'")
mod("subprocess.run(['/tmp/euler-stricthigh-all',A],env=env,timeout=cap or None,stdout=subprocess.DEVNULL);assert not z.returncode","subprocess.run(['/tmp/euler-stricthigh-all',A],env=env,timeout=cap or None,stdout=subprocess.DEVNULL,preexec_fn=lambda:__import__('resource').setrlimit(__import__('resource').RLIMIT_FSIZE,(90<<20,90<<20)));\n   if z.returncode in (-25,153):counters[1]+=1;continue\n   assert not z.returncode")
exec(compile(s,str(t/'short.py'),'exec'))
