from pathlib import Path
from sys import argv
p=Path(__file__).resolve().parent
s=(p/"swgroup.cpp").read_text()
a="for(int i=0;i<fixed;i++)cuts.push_back(1<<order[i]);\n for(int i=fixed;i<5;i+=2)cuts.push_back((1<<order[i])|(1<<order[i+1]));"
b="for(int i=fixed;i<7;i+=2)cuts.push_back((1<<order[i])|(1<<order[i+1]));\n for(int i=0;i<fixed-1;i++)cuts.push_back(1<<order[i]);"
assert s.count(a)==1
Path(argv[1]).write_text(s.replace(a,b))

