from verify_eight_twodefect_union import gather,h
import os,subprocess,sys
def go():
 B=gather();rows={34:[],35:[]}
 for s in(h/'eight_reduced_30.dat').open():
  t=s.split();i,n=int(t[0]),int(t[4])
  if n in rows and i not in B:rows[n].append(s)
 for j,ss in rows.items():(h/f'eight_native_focus{j}.dat').write_text(''.join(ss));print('uncleared circuit count',j,'frozen updated native-atlas shortlist',len(ss),flush=True)
if __name__=='__main__':go()
