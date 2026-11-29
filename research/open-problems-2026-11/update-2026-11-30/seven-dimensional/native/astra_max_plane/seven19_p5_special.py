"""Combine 6413 ordinary exact prices with the *same* missing raw profile 409 after marking labels 0,2,4,5 so all 127 native points are exposed individually. Store, or replay both levels from their regenerated data. Other mark counts independently agree."""
from pathlib import Path
import sys,json,gzip
from seven19_fast_cert_audit import run,get,pack
D=Path(__file__).resolve().parent/'certificate_examples';G=218103940
def main(j,j2,src=None,src2=None):
 a=D/f'seven19_p5_g{G}.json.gz';b=D/f'seven19_p5_g{G}_409_native.json.gz';J=get(j);J2=get(j2);assert len(J['profiles'])==6414 and J2['profiles']==[J['profiles'][409]]and J2['autos']==1 and len(J2['point_groups'])==127
 if src:
  pack(J,src,a,True);pack(J2,src2,b)
 run(j,a,[409]);run(j2,b)
if __name__=='__main__':main(*sys.argv[1:])
