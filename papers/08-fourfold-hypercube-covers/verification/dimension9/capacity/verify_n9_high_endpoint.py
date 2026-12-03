"""Check the exact weight and real trace rank of each CRT output."""
import argparse
from collections import Counter
from math import gcd
from pathlib import Path


LAYER_WEIGHTS = (0, 4953, 982, 371, 157, 100)
RANK_PRIME = 257


def trace_rank(hits):
    basis = []
    for hit in hits:
        row = [(hit >> label) & 1 for label in range(9)]
        for pivot, basis_row in basis:
            factor = row[pivot]
            if factor:
                row = [(x - factor * y) % RANK_PRIME for x, y in zip(row, basis_row)]
        if any(row):
            pivot = next(i for i, value in enumerate(row) if value)
            scale = pow(row[pivot], -1, RANK_PRIME)
            basis.append((pivot, [(value * scale) % RANK_PRIME for value in row]))
    return len(basis)


def verify(directory, all_even):
    threshold = 32834 if all_even else 29637
    denominator_step = 2 if all_even else 4
    by_stratum = Counter()
    by_denominator = Counter()
    by_rank = Counter()
    seen = set()
    for zeros in range(5):
        for units in range(5 - zeros):
            path = directory / f"high_{units}_{zeros}.txt"
            for line in path.read_text().splitlines():
                denominator, weight, *numerators = map(int, line.split())
                assert 4 <= denominator <= 195 and denominator % denominator_step == 0
                assert len(numerators) == 10 and sum(numerators) == 2 * denominator
                assert gcd(denominator, *numerators) == 1
                assert numerators.count(denominator) == units and numerators.count(0) == zeros
                key = tuple(sorted(numerators))
                assert key not in seen
                seen.add(key)

                hits = [
                    word
                    for word in range(1, 512)
                    if sum(numerators[i] for i in range(9) if (word >> i) & 1) == denominator
                ]
                layers = [min(word.bit_count(), 10 - word.bit_count()) for word in hits]
                assert weight >= threshold and weight == sum(LAYER_WEIGHTS[layer] for layer in layers)
                rank = trace_rank(hits)
                assert rank < 9, (denominator, weight, numerators)
                by_stratum[units, zeros] += 1
                by_denominator[denominator] += 1
                by_rank[rank] += 1

    if all_even:
        assert by_stratum == {(4, 0): 74} and by_denominator == {4: 45, 6: 29}
        assert by_rank == {8: 74}
    else:
        assert by_stratum == {(4, 0): 388, (3, 1): 43} and by_rank == {8: 431}
    print(
        f"PASS threshold {threshold}: strata {dict(by_stratum)}, "
        f"denominators {dict(sorted(by_denominator.items()))}, ranks {dict(by_rank)}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--all-even", action="store_true")
    args = parser.parse_args()
    verify(args.directory, args.all_even)
