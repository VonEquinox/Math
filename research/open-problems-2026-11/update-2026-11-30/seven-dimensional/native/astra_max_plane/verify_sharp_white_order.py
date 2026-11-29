"""Exact full red quotient algebra, no inverse local variables. The two systems
are equal at the single white through m-2; at degree ma+a-1 they differ by 1."""
from verify_guardo_first_jumps import graph
for m in (3,4,5,6):
 a=m;D=a*m+a-1;z0=graph(a,a,m,D);z1=graph(a,m-1,m,D)
 assert (z0,z1)==(m,m-1)
 print('m,a,D',m,a,D,'raw Hasse',z0,z1,flush=True)
