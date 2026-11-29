"""Exact CNF for necessary support conditions of two xc=6 hexagons with 11 terms.

The encoder never requires a matrix entry to be positive merely because its
row and columns are compatible; compatibility only makes it eligible. The
matching witnesses certify eligibility, not simultaneous actual use.
"""
from itertools import combinations, product
from pathlib import Path
from typing import NamedTuple

N = 6
V = range(N)
R = 11


class SupportCase(NamedTuple):
    mixed: int
    left_only: int
    right_only: int

    def labels(self):
        a, m = self.left_only, self.mixed
        return tuple(range(a + m)), tuple(range(a, R))

    def key(self):
        return f"{self.mixed:02d}_{self.left_only}_{self.right_only}"


CASES = tuple(SupportCase(m, a, 11-m-a)
              for m in range(1,12)
              for a in range((11-m)//2+1)
              if a <= 5-(m+2)//3 and 11-m-a <= 5-(m+2)//3)
assert CASES == tuple(SupportCase(*x) for x in [
    (3,4,4),(5,3,3),(6,2,3),(7,2,2),(8,1,2),(9,0,2),(9,1,1),(10,0,1),(11,0,0)])


class CNF:
    def __init__(self):
        self.names = {}
        self.clauses = []

    def var(self, name):
        if name not in self.names:
            self.names[name] = len(self.names) + 1
        return self.names[name]

    def add(self, *lits):
        assert all(isinstance(x,int) and x for x in lits)
        assert len(lits)==len(set(lits)) and not any(-x in lits for x in lits)
        self.clauses.append(lits)

    def conjunction_witness(self, name, *rules):
        a = self.var(name)
        for b in rules:
            self.add(-a, b)
        return a

    def dimacs(self):
        return f"p cnf {len(self.names)} {len(self.clauses)}\n" + "".join(
            " ".join(map(str,c))+" 0\n" for c in self.clauses)

    def smt(self, proof, timeout=120000):
        # "i" records of the Z3 SAT DRAT trace must be checked against the
        # original DIMACS by replay.py before crediting this proof.
        out = [f'(set-option :timeout {timeout})',
               "(set-option :sat.drat.binary false)",
               f'(set-option :sat.drat.file "{proof}")']
        out.extend(f"(declare-const x{i} Bool)" for i in range(1, len(self.names)+1))
        def sl(i):
            return f"x{i}" if i>0 else f"(not x{-i})"
        out.extend("(assert " + (sl(c[0]) if len(c)==1 else
                    "(or " + " ".join(map(sl,c)) + ")") + ")" for c in self.clauses)
        out.append("(check-sat-using sat)")
        return "\n".join(out)+"\n"


def encode(case):
    assert case.mixed+case.left_only+case.right_only == R
    cnf = CNF()
    labels = case.labels()

    def has(side,k,r):
        return cnf.var(("row positive",side,k,r))

    def ok(side,k,x):
        return cnf.var(("vertex compatible",side,k,x))

    for side in (0,1):
        for k in range(R):
            if k in labels[side]:
                cnf.add(*(has(side,k,r) for r in V))
            else:
                for r in V:
                    cnf.add(-has(side,k,r))
            for x in V:
                h = ok(side,k,x)
                a, b = has(side,k,x), has(side,k,(x-1)%N)
                cnf.add(-h,-a)
                cnf.add(-h,-b)
                cnf.add(h,a,b)
            cnf.add(*(ok(side,k,x) for x in V))
        for r in V:
            for four in combinations(labels[side],4):
                cnf.add(*(-has(side,k,r) for k in four))

        # Fix the other factor's vertex, and demand two independent injections
        # into the eligible labels: one for rows, and one for vertices.
        other = 1-side
        for y,t in product(V,("rows","vertices")):
            ww = {}
            for h in V:
                for k in labels[side]:
                    cal = has(side,k,h) if t=="rows" else ok(side,k,h)
                    ww[h,k] = cnf.conjunction_witness(
                        ("matching",side,y,t,h,k), cal, ok(other,k,y))
                cnf.add(*(ww[h,k] for k in labels[side]))
            for k in labels[side]:
                for x,x2 in combinations(V,2):
                    cnf.add(-ww[x,k],-ww[x2,k])

        # Every strictly positive cell must have an eligible generator.
        for r,x,y in product(V,repeat=3):
            if x in (r,(r+1)%N):
                continue
            c = [cnf.conjunction_witness(("covered",side,r,x,y,k),
                 has(side,k,r),ok(side,k,x),ok(other,k,y)) for k in labels[side]]
            cnf.add(*c)

    return cnf


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("dir", type=Path)
    p.add_argument("--case", choices=[x.key() for x in CASES])
    a = p.parse_args()
    a.dir.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        if a.case and a.case!=case.key():
            continue
        cnf = encode(case)
        key = case.key()
        proof = a.dir/f"hex_{key}.trace"
        (a.dir/f"hex_{key}.cnf").write_text(cnf.dimacs())
        (a.dir/f"hex_{key}.smt2").write_text(cnf.smt(proof))
        print(key,len(cnf.names),len(cnf.clauses))

