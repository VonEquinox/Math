"""Original hard lower engine; bounded only in scratch/time, any limit discards the entire trial, never produces a NO receipt."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'quick_tmp.py').read_text();a="subprocess.run(['/tmp/euler-stricthigh-all',A],env=env,timeout=cap or None,stdout=subprocess.DEVNULL);assert not z.returncode"
b="subprocess.run(['/tmp/euler-stricthigh-all',A],env=env,timeout=cap or None,stdout=subprocess.DEVNULL,preexec_fn=lambda:__import__('resource').setrlimit(__import__('resource').RLIMIT_FSIZE,(80<<20,80<<20)));\n   if z.returncode in (-25,153):counters[1]+=1;continue\n   assert not z.returncode"
assert s.count(a)==1;s=s.replace(a,b);exec(compile(s,str(p/'quick_bounded_h8.py'),'exec'))
