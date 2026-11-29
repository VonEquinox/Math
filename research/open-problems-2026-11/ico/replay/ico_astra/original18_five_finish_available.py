"""Consume available exact orbit loci out of order. No conclusion is inferred from files that have not finished. Re-evaluate all cut points/pencils/plane extreme rays as in primary golden checker."""
from original18_five_endpoint_finish import *
def adapt(k,step):
 a=inspect.getsource(main);a=a.replace('for D,o,g in cases[k::step]:',"for _cycle in range(1000):\n   left=0\n   for D,o,g in cases[k::step]:")
 i=a.index('   f=d/');j=a.index('   solve(');rest=a[j:].replace('   solve','    solve',1)
 a=a[:i]+"""    f=d/('_'.join(map(str,D))+'_flats.json');out=d/('_'.join(map(str,D))+'_real.json')
    if out.exists():continue
    left+=1
    if not f.exists():continue
"""+rest+"\n   if not left:break\n   time.sleep(2)"
 ns={};exec(a,main.__globals__,ns);ns['main'](k,step)
if __name__=='__main__':adapt(*map(int,sys.argv[1:3]))
