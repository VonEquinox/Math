"""The correct independent quotas for a removed direct native are 25−3p,25−3(13−p). Explicitly enumerate this weaker per-shore budget; all raw uses of full 26-target rich menus still safely upper bound true use after deleting one target."""
from original18_four_two_shore_cover import *
import inspect,tempfile
def main():
 src=inspect.getsource(run).replace("h/'original18_four_independent'","h/'original18_four_independent_optional_actual'").replace('for a in range(4,8):walk(all0,all0,26-3*a,26-3*(14-a),(),())','for a in range(4,7):walk(all0,all0,25-3*a,25-3*(13-a),(),())');ns={};exec(src,run.__globals__,ns)
 for f in sorted((h/'original18_fourdef').glob('*_flats.json')):ns['run'](tuple(map(int,f.stem.split('_')[:4])))
 import verify_original18_four_slopes_independent as vr,verify_original18_four_optional_independent as op
 # Reuse independent literal-column endpoint verifier, with these independently forced necessary spaces.
 base=inspect.getsource(vr.main).replace("h/'original18_four_independent'","h/'original18_four_independent_optional_actual'")
 osrc=inspect.getsource(op.main).replace('rr=inspect.getsource(v.main).replace','rr=BB.replace');n={};exec(osrc,dict(op.__dict__,BB=base),n);n['main']()
if __name__=='__main__':main()
