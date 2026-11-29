from pathlib import Path
import sys
h=Path(__file__).resolve().parent
s=(h/'nine_six_signed_subsets.py').read_text().replace(" selected={};rk={}"," need={j:t for j,t in need.items()if len(t)<10};selected={};rk={}").replace("dst=L/f'signedRun{k}.log'","dst=L/f'signedLightRun{k}.log'")
context={'__file__':str(h/'nine_six_signed_subsets.py'),'__name__':'alt'};exec(s,context)
if __name__=='__main__':context['run'](*map(int,sys.argv[1:]))
