from verify_eight_small_defect_union import check,h,Counter
def go():
 B=check();N={int(v[0]):int(v[4])for l in(h/'eight_reduced_30.dat').open()if(v:=l.split())}
 for typ,fn,num,want in [('native unrestricted min-17','global17',45112,'PASS independent unrestricted all-axis'),('exact signed three-side capacity','signed4dim',120767,'PASS signed four-dimensional capacities independently')]:
  F=h/f'eight_axis_{fn}_independent.log'
  if want not in F.read_text():print('temporarily not counted pending opposite replay',fn,flush=True);continue
  Z={int(v[0])for l in(h/f'eight_axis_{fn}.dat').open()if(v:=l.split())and v[1]=='1'};assert len(Z)==num;print(typ,'standalone',len(Z),'new disjoint physical dictionary exclusions',len(Z-B),flush=True);B|=Z
 print('PASS true unrestricted four-dimensional transfer census',len(B),'excluded',len(N)-len(B),'remaining',sorted(Counter(N[j]for j in N.keys()-B).items()),flush=True);return B
if __name__=='__main__':go()
