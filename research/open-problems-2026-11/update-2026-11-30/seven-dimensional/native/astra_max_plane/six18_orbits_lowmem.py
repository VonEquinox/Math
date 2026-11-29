"""Semantics-preserving table compaction for the existing complete 6D edge-count spectrum generator. Fourier coefficients of a noncut low sheet are within [−23,23]. Permutation images use 16 nibble lookup tables rather than 8 byte tables (same 63-bit result)."""
from pathlib import Path
import sys
assert len(sys.argv)==2 and Path(sys.argv[1]).resolve()!=Path(__file__).resolve().parent.parent/'astra_cube6/small/edge5_orbits.cpp', 'provide only a NEW output file';
P=Path(__file__).parent.parent/'astra_cube6/small/edge5_orbits.cpp';s=P.read_text()
s=s.replace('#include <bits/stdc++.h>','\n'.join('#include <'+h+'>'for h in 'algorithm array vector iostream fstream map unordered_map unordered_set numeric cassert utility cstdint cstdlib string cmath'.split()))
s=s.replace('U H;array<int,42>F;','U H;array<signed char,42>F;').replace('vector<array<array<U,256>,8>>tab','vector<array<array<U,16>,16>>tab')
s=s.replace('for(int j=0;j<8;j++){r|=tab[p][j][x&255];x>>=8;}','for(int j=0;j<16;j++){r|=tab[p][j][x&15];x>>=4;}')
s=s.replace('array<array<U,256>,8>m{};for(int c=0;c<8;c++)for(int a=1;a<256;a++){int u=c*8+__builtin_ctz(a);','array<array<U,16>,16>m{};for(int c=0;c<16;c++)for(int a=1;a<16;a++){int u=c*4+__builtin_ctz(a);')
s=s.replace('int main(int ac,char**av){Ed=','int main(int ac,char**av){R.reserve(224000);tab.reserve(5040);per.reserve(5040);Ed=')
assert 'array<U,256>'not in s and 'x&255'not in s and 'array<signed char,42>'in s
Path(sys.argv[1]).write_text(s)
