from verify_eight_4d_union import go,h,Counter
def current():
 B=go();NN={int(z[0]):int(z[4])for l in(h/'eight_reduced_30.dat').open()if(z:=l.split())};T={int(z[0])for l in(h/'eight_axis_global18.dat').open()if(z:=l.split())and z[1]=='1'};assert len(T)==89366 and 'PASS independent all-axis >=18' in(h/'eight_axis_global18_independent.log').read_text();print('inherited eleven-source real 4D minimum 18; standalone 89366, new physically distinct deletions',len(T-B),flush=True);B|=T;R=set(NN)-B;print('PASS inherited-18 unrestricted original eight-direction union',len(B),'excluded',len(R),'surviving',sorted(Counter(NN[j]for j in R).items()),flush=True);(h/'eight_frontier18_ids.dat').write_text(''.join(str(i)+'\n'for i in sorted(R)));return B,R
if __name__=='__main__':current()
