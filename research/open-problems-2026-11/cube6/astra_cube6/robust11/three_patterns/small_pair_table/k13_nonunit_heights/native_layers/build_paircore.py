from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'layers.cpp').read_text();s=s[:s.index('bool pairsfull()')]+s[s.index('void setup()'):s.index('int main(')]
head='\n'.join('#include <'+x+'>'for x in 'algorithm array cassert cstdint cstdlib fstream iostream numeric map set string tuple utility vector'.split())
s=s.replace('#include <bits/stdc++.h>',head);(p/'paircore.hpp').write_text(s)
