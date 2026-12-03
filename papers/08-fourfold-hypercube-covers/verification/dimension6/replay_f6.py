"""Generate the trace catalogs and run the full dimension-six lower bound."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def replay(scratch, compiler):
    source = Path(__file__).resolve().parent
    generator = scratch / "trace-census"
    subprocess.run(
        [compiler, "-O2", "-std=c++17", source / "real_types.cpp", "-o", generator],
        check=True,
    )
    catalogs = {}
    for dimension, expected in ((5, 2629), (6, 223559)):
        catalog = scratch / f"planes{dimension}.txt"
        with (scratch / f"orbits{dimension}.txt").open("w") as rows:
            subprocess.run([generator, str(dimension), catalog], stdout=rows, check=True)
        traces = set(map(int, catalog.read_text().splitlines()))
        assert len(traces) == expected
        catalogs[dimension] = catalog
        if dimension == 5:
            areas = [trace.bit_count() for trace in traces]
            assert areas.count(16) == 15 and all(area <= 12 or area == 16 for area in areas)

    results = scratch / "results"
    env = {
        **os.environ,
        "CLIFTON5_CATALOG": str(catalogs[5]),
        "CLIFTON6_CATALOG": str(catalogs[6]),
        "CLIFTON_OUTPUT": str(results),
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
    }
    subprocess.run(
        [sys.executable, source / "verify_no_cut.py", scratch / "orbits6.txt"],
        check=True,
    )
    for script in ("enumerate5.py", "lift5.py"):
        subprocess.run([sys.executable, source / script], env=env, check=True)

    envelope_graphs = [json.loads(path.read_text()) for path in results.glob("enum5g*.json")]
    assert len(envelope_graphs) == 37
    assert sum(bool(graph["solutions"]) for graph in envelope_graphs) == 8
    assert sum(len(graph["solutions"]) for graph in envelope_graphs) == 53
    lifts = json.loads((results / "lift5_results.json").read_text())
    assert len(lifts) == 50 and all(entry["witness"] is None for entry in lifts)
    assert max(max(entry["sizes"]) for entry in lifts) == 28
    print(
        "PASS dimension 6: 53 envelope multisets across eight graphs, zero lifts "
        f"across 50 markings ({sum(entry['nodes'] for entry in lifts)} lift nodes)."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default=os.environ.get("CXX", "g++"))
    args = parser.parse_args()
    with TemporaryDirectory(prefix="clifton-f6-") as directory:
        replay(Path(directory), args.compiler)
