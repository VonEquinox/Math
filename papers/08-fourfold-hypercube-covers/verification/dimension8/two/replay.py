"""Regenerate and verify the dimension-eight branch with two even denominators."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


SOURCES = Path(__file__).resolve().parent
MODEL_COUNT = 120
MODEL_BUILDER = "eight_two_bad_models.py"
PRIMARY_SCRIPTS = (
    "eight_two_init.py",
    "eight_two_form_projection.py",
    "eight_two_fullforms.py",
)
PRIMARY_REPORT = re.compile(
    r"cliques (\d+) active (\d+) fullMod4 (\d+) area (\d+) rankSurv (\d+)"
)
INDEPENDENT_REPORT = re.compile(r"(\d+) glued (\d+) complete (\d+) area (\d+)")


def run_python(scratch, script):
    with (scratch / Path(script).with_suffix(".log")).open("w") as log:
        subprocess.run(
            [sys.executable, "-B", script],
            cwd=scratch,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )


def compile_source(compiler, scratch, name):
    subprocess.run(
        [compiler, "-O3", "-std=c++17", str(SOURCES / (name + ".cpp")), "-o", name],
        cwd=scratch,
        check=True,
    )
    return scratch / name


def read_generated_models(scratch):
    with (scratch / "eight_two_bad_codes.txt").open() as model_file:
        if int(model_file.readline()) != MODEL_COUNT:
            raise ValueError("Unexpected model count")
        masks = []
        for index in range(MODEL_COUNT):
            model_file.readline()
            forms = tuple(map(int, model_file.readline().split()))
            if len(forms) != 13:
                raise ValueError(f"Incorrect form row in model {index}")
            masks.append(forms[-2:])
            for _ in range(13):
                model_file.readline()
        if model_file.read().strip():
            raise ValueError("Unexpected extra models")
    return masks


def verify_form_agreement(scratch, masks):
    """Compare both eliminations on the second code's seven-vector kernel bases."""
    data = (scratch / "n8_ind_models.txt").read_text().splitlines()
    if int(data[0]) != MODEL_COUNT or len(data) != 1 + 15 * MODEL_COUNT:
        raise ValueError("Unexpected independent model layout")
    for index, mask in enumerate(masks):
        start = 1 + 15 * index
        independent_rows = data[start:start + 15]
        primary_rows = (scratch / "n8_two_inputs" / f"{index:03d}.txt").read_text().splitlines()
        if independent_rows[:14] != primary_rows[:14]:
            raise ValueError(f"Form reductions have different input in model {index}")
        if tuple(map(int, independent_rows[0].split()))[-2:] != mask:
            raise ValueError(f"Unexpected row masks for model {index}")
        with (scratch / "n8_two_forms" / f"{index:03d}.txt").open() as primary:
            if int(primary.readline()) != 1:
                raise ValueError(f"Expected one denominator choice in model {index}")
            delta0, delta1, *first = map(int, primary.readline().split())
        second = list(map(int, independent_rows[-1].split()))
        if (delta0, delta1) != (1, 1) or first[:2] != second[:2]:
            raise ValueError(f"Form reductions disagree on denominators or rank in model {index}")
        for row in range(2):
            offset = 2 + 14 * row
            first_basis = first[offset:offset + 7]
            first_form = first[offset + 7:offset + 14]
            second_basis = second[offset:offset + 7]
            second_form = second[offset + 7:offset + 14]
            coordinates = {0: (0, 0)}
            for position, vector in enumerate(first_basis):
                coordinates.update({
                    point ^ vector: (bits | (1 << position), image ^ first_form[position])
                    for point, (bits, image) in coordinates.items()
                })
            if len(coordinates) != 128 or any(point not in coordinates for point in second_basis):
                raise ValueError(f"Kernel basis disagreement in model {index}, even row {row}")
            for i, j in combinations(range(7), 2):
                left = (coordinates[second_basis[i]][1] & coordinates[second_basis[j]][0])
                right = (second_form[i] >> j) & 1
                if left.bit_count() % 2 != right:
                    raise ValueError(f"Alternating form disagreement in model {index}, even row {row}")
    print("Both eliminations agree on all 240 alternating forms.", flush=True)


def execute_model(job):
    method, index, command, scratch = job
    result = subprocess.run(command, cwd=scratch, capture_output=True, text=True, check=False)
    log = scratch / f"{method}-{index:03d}.log"
    log.write_text(result.stderr + result.stdout)
    if result.returncode:
        raise RuntimeError(f"{method} model {index} exited {result.returncode}\n{result.stderr}")
    pattern = PRIMARY_REPORT if method == "primary" else INDEPENDENT_REPORT
    match = pattern.fullmatch(result.stderr.strip())
    if match is None:
        raise RuntimeError(f"Unexpected output for {method} model {index}\n{result.stderr}")
    counts = tuple(map(int, match.groups()))
    if method == "independent" and counts[0] != index:
        raise RuntimeError(f"Independent checker reported the wrong model for {index}")
    if result.stdout.strip() or counts[-1] or (method == "primary" and counts[-2]):
        raise RuntimeError(f"{method} model {index} survived the area test")
    return method, index, counts


def replay(arguments, scratch):
    selected = ("primary", "independent") if arguments.method == "both" else (arguments.method,)
    shutil.copyfile(SOURCES / MODEL_BUILDER, scratch / MODEL_BUILDER)
    run_python(scratch, MODEL_BUILDER)
    masks = read_generated_models(scratch)
    same_mask = [index for index, (first, second) in enumerate(masks) if first == second]
    if len(same_mask) != 11:
        raise ValueError("Expected 11 models with equal even masks")
    print(f"Generated {len(masks)} models, including {len(same_mask)} with equal even masks.", flush=True)

    jobs = []
    if "primary" in selected:
        for script in PRIMARY_SCRIPTS:
            shutil.copyfile(SOURCES / script, scratch / script)
        run_python(scratch, "eight_two_init.py")
        run_python(scratch, "eight_two_fullforms.py")
        tetra = compile_source(arguments.compiler, scratch, "eight_two_tetra")
        (scratch / "n8_two_tets").mkdir()
        with (scratch / "tetrahedra.log").open("w") as log:
            subprocess.run(
                [tetra, "eight_two_bad_codes.txt", "n8_two_tets/t"],
                cwd=scratch,
                stdout=log,
                check=True,
            )
        primary = compile_source(arguments.compiler, scratch, "eight_two_double_symplectic")
        for index in range(MODEL_COUNT):
            command = [
                primary,
                f"n8_two_inputs/{index:03d}.txt",
                f"n8_two_tets/t{index}.txt",
                f"n8_two_forms/{index:03d}.txt",
            ]
            jobs.append(("primary", index, command, scratch))
    if "independent" in selected:
        script = "verify_two_form_independent.py"
        shutil.copyfile(SOURCES / script, scratch / script)
        run_python(scratch, script)
        independent = compile_source(arguments.compiler, scratch, "eight_two_union_verify")
        for index in range(MODEL_COUNT):
            command = [independent, "n8_ind_models.txt", str(index)]
            jobs.append(("independent", index, command, scratch))
    if arguments.method == "both":
        verify_form_agreement(scratch, masks)

    reports = {method: {} for method in selected}
    print(f"Running {len(jobs)} exact searches on {arguments.jobs} worker(s).", flush=True)
    with ThreadPoolExecutor(max_workers=arguments.jobs) as pool:
        for method, index, counts in pool.map(execute_model, jobs):
            reports[method][index] = counts
    if "primary" in reports:
        rows = reports["primary"]
        total = sum(counts[2] for counts in rows.values())
        common = sum(rows[index][2] for index in same_mask)
        if (total, common) != (6_897_120, 6_887_008):
            raise ValueError(f"Unexpected primary basis counts: {total}, {common}")
        print(f"Primary: {total:,} rooted bases, {common:,} with equal even masks, 0 area survivors.")
    if "independent" in reports:
        rows = reports["independent"]
        glued = sum(counts[1] for counts in rows.values())
        total = sum(counts[2] for counts in rows.values())
        common = sum(rows[index][2] for index in same_mask)
        if (glued, total, common) != (189_750, 6_895_841, 6_887_008):
            raise ValueError(f"Unexpected independent basis counts: {glued}, {total}, {common}")
        print(f"Independent: {glued:,} glued supports, {total:,} rooted bases, 0 area survivors.")
    print("PASS dimension eight, two even denominators.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=("both", "primary", "independent"), default="both")
    parser.add_argument("--compiler", default="c++", help="C++17 compiler executable")
    parser.add_argument("--jobs", type=int, default=1, help="number of parallel model searches")
    parser.add_argument("--output-dir", type=Path, help="retain generated inputs and logs here")
    arguments = parser.parse_args()
    if arguments.jobs < 1:
        parser.error("--jobs must be positive")
    compiler = shutil.which(arguments.compiler)
    if compiler is None:
        parser.error(f"compiler not found: {arguments.compiler}")
    arguments.compiler = str(Path(compiler).absolute())
    if arguments.output_dir:
        scratch = arguments.output_dir.resolve()
        scratch.mkdir(parents=True, exist_ok=True)
        if any(scratch.iterdir()):
            parser.error(f"output directory must be empty: {scratch}")
        replay(arguments, scratch)
    else:
        with TemporaryDirectory(prefix="cube-eight-two-") as temporary:
            replay(arguments, Path(temporary))


if __name__ == "__main__":
    main()
