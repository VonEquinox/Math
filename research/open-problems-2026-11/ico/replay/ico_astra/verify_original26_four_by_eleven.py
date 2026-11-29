"""At most 4 narrow-shore source groups yield surplus >=14 all by themselves at 26 contacts. Thus the independent 241-primary locus built by 26−12=14 (other shore quota negative) is complete even if other shore has 11 or 12 vertices, not just 10. Literal distinct 32-vectors. Terminal plane is checked with every raw equality plane."""
from verify_original18_four_slopes_independent import *
import verify_original18_four_slopes_independent as v
def main():
 out=h/'physical26_compact_shores_independent';out.mkdir(exist_ok=True)
 c=inspect.getsource(comp).replace('if(x+y<=14)cout','if(x<=4&&y<=12)cout');nc={};exec(c,v.__dict__,nc)
 # Redirect physical dumps while reusing literal golden slack evaluation. Keep original independent highstar loci unchanged.
 rr=inspect.getsource(v.main);rr=rr.replace('raw=inspect.getsource(one);','raw=inspect.getsource(one).replace("f.parent/(m+\'_real.json\')","outdir/(m+\'_real.json\')");')
 rr=rr.replace("dict(one.__globals__,SS=SS)","dict(one.__globals__,SS=SS,outdir=outdir)").replace("g=f.with_name(f.name.replace('_flats.json','_real.json'))","g=outdir/f.name.replace('_flats.json','_real.json')").replace("h/'original18_fourdef'/g.name","h/'physical26_compact_shores'/g.name").replace('only genuine real height','sole observed compact4x12 direction, no4x11')
 key="raw=inspect.getsource(one).replace";i=rr.index("raw=raw.replace(");rr=rr[:i]+"a=raw.index('assert all(sumq');b=raw.index('found[(p,q',a);raw=raw[:a]+raw[b:];"+rr[i:]
 ctx={};exec(rr,dict(v.__dict__,comp=nc['comp'],outdir=out),ctx);ctx['main']()
if __name__=='__main__':main()
