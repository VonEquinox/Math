from nine_six_pure_physical import h,L,D
import sys
def prep():
 from nine_six_certificate_coverage import R,pending
 keys=sorted((j,m)for j in R if len(pending.get(j,()))<=4 for m in pending.get(j,()))
 (L/'signed11_last_hard.dat').write_text(''.join(f'{j} {m}\n'for j,m in keys));print(keys)
def run(k,st,cap):
 s=(h/'nine_six_signed_subsets.py').read_text().replace("L/'signed11_needed.dat'","L/'signed11_last_hard.dat'").replace("dst=L/f'signedRun{k}.log'","dst=L/f'signedDeepRun{k}.log'");e={'__file__':str(h/'nine_six_signed_subsets.py'),'__name__':'mod'};exec(s,e);e['run'](k,st,cap)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:run(*map(int,sys.argv[1:]))
