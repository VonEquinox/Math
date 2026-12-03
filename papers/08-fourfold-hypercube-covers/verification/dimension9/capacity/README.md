# Nine-dimensional capacity calculations

From the paper directory, use Python 3.10 or later, Bash, and GNU C++17. Set `CXX` to the compiler executable when `g++` is unavailable by that name.

```sh
work_dir="$(mktemp -d)"
python3 verification/dimension8/replay_eight_census.py --output-dir "$work_dir/eight"
bash verification/dimension9/capacity/replay_caps.sh "$work_dir/eight/primary.tsv" "$work_dir/capacity"
bash verification/dimension9/capacity/replay_n9_high.sh "$work_dir/high"
```

`replay_caps.sh` regenerates all projected layer vectors from the local eight-dimensional catalogue. The first independent validator adjoins exact cut profiles before evaluating the witness for eight or more even denominators. The resulting oriented bounds are `8120940` and `13420016`, and eight even rows with six odd rows fall short of `147048000`.

The same launcher regenerates the regular split profiles and the rank-six and rank-seven sign slices. It checks single-row caps `39990` and `67089`, verifies the thirteen eligible odd types by direct substitution, and uses the provided nonnegative integer multipliers to check the twenty first-stage and fifty-six second-stage separators. The exact validators use the integer price vectors directly.

`replay_n9_high.sh` generates modular lists once and runs two bounded integer lifts. For denominators divisible by four, the threshold 29,637 gives 388 and 43 survivors in the only two nonempty coefficient strata. For all even denominators at least four, the threshold 32,834 gives 74 survivors, 45 with denominator four and 29 with denominator six. The verifier recomputes the weights over all 511 nonzero vertices and reports rank eight for every survivor in both checks.
