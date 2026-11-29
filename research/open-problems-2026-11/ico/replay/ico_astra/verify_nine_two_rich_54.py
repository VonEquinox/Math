from pathlib import Path
import sys
from nine_five_four_ferrers_independent import go
from verify_nine_disjoint_rich import reports
h=Path(__file__).resolve().parent;D=h/'nine_two_rich'
def main():
 go();R=set(map(int,(D/'ids54.dat').read_text().split()));assert len(R)==7
 A,o=reports(D,'physical54_?.log','nineD');assert A==R and not o
 print('PASS exactly two native rich lines, sizes 5 and 4, sharing a native direction, correctly excluding cases with any third rich line: 19 physical real orientation classes, 7 rank/positive circuit dictionaries all complete NONE. Three-line extra ties NOT counted.')
if __name__=='__main__':main()
