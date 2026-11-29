from pathlib import Path
import original_eleven_cellcaps as c
import k6_failure_graph_restriction as k
import sys
c.faces=k.faces;c.loc=k.T
for s in sys.argv[1:]:c.calc(int(s))
