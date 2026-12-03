"""Check the five-bit syndrome endpoint for two distinct four-even masks."""

from itertools import combinations


survivors = []
for marked_rank in range(2, 6):
    marked_coordinates = (1 << marked_rank) - 1
    for extra_column in range(1, marked_coordinates + 1):
        if extra_column.bit_count() % 2:
            continue
        for first_syndrome, second_syndrome in combinations(range(1, 32), 2):
            for first, second in (
                (first_syndrome, second_syndrome),
                (second_syndrome, first_syndrome),
            ):
                syndromes = (first, second, first ^ second)
                bounds = (3, 2, 4)
                if all(
                    syndrome.bit_count() >= bound
                    and (syndrome.bit_count() > bound or not (syndrome & marked_coordinates))
                    and 1 + (syndrome ^ extra_column).bit_count() > bound
                    for syndrome, bound in zip(syndromes, bounds)
                ):
                    survivors.append((marked_rank, extra_column, first, second))

assert not survivors, survivors
print("PASS four-even distinct-mask syndrome endpoint: no survivors.")
