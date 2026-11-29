from verify_eight_balanced_axis_union import check,h,Counter
def gather():
 B=check();N={int(v[0]):int(v[4])for l in(h/'eight_reduced_30.dat').open()if(v:=l.split())};p=h/'eight_axis_twodefect.dat';R={int(v[0])for l in p.open()if(v:=l.split())and v[1]=='1'};assert len(R)==102347;assert 'PASS independent enlarged all-real'in(h/'original_twodef_direct.log').read_text()and 'PASS independent native mixed zero/two-defect'in(h/'eight_axis_twodefect_independent.log').read_text();print('extra genuine 0 or 2 defect balanced cut',len(R),'new independent physical ids',len(R-B),flush=True);B|=R;print('PASS exact mixed-two-defect source-union',len(B),'excluded',len(N)-len(B),'remaining',sorted(Counter(N[i]for i in N.keys()-B).items()),flush=True);return B
if __name__=='__main__':gather()
