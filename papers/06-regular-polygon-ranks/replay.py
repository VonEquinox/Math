"""Prepare and run the exact lower-bound computations in a separate directory."""

import argparse
import gzip
import hashlib
from pathlib import Path, PurePosixPath
import shutil
import stat
import subprocess
import tempfile
from zipfile import ZipFile


# Compressed inputs, in extraction order. The 58 sequence has intentional
# replacements. The other sequences have one input each.
ASSETS = {
    "25-48": (
        ("regular-polygons-25-48-exact-certificate.zip",
         "492365d1ac7da43b4d793c993d5db845ae60036fe94d7cb700fcd39581b20f31"),
    ),
    "58": (
        ("regular-polygons-49-58-and-local-arc-certificates.zip",
         "d3250b55a0ee0e8353b70ee90e67dab79c79afa025f1ea56f549836f1cf8f0bf"),
        ("regular-polygon-58-min68-supplement.zip",
         "effc2b8923516ad93d4da7eb7c6b35bd137331bbe000456ce6c8b2f2b5c1508d"),
        ("regular-polygon-58-at-least-71-facets.zip",
         "e767e1e76e8972ead8ee7af83a15682ad3002fac6d14c610d8b6c43c9dc31f8b"),
        ("regular-polygon-58-after71-structure.zip",
         "1c92021e46c83abc4631d15c0f98ce82c229e7cf9b7c562432d525d1b4687f77"),
        ("regular-polygon-58-only76.zip",
         "3049d8f39054767f0d21f15f976243ecf50186256933938f6c472657ffe5a938"),
        ("regular-polygon-58-exact-f76.zip",
         "b183ed272997d29f4fd2aeec4e47d3220ab4d3525b8077b54f56f0640ee28c84"),
    ),
    "59": (
        ("regular-polygon-59-and-49-free-standalone.zip",
         "186e924fd40b74e8d0c68dff21b2dfe8204d2df05b085e1ecd446f9b57750220"),
    ),
    "60": (
        ("regular-polygon-60-exact-certificate.zip",
         "7459993ee51c5be863d63192396973caf5380c9fd437eb741796cb9836ab8784"),
    ),
    "61-64": (
        ("regular-polygons-61-64-exact-certificate.zip",
         "80be223fb4c53fcf66c7202174a7ba4d90cfe2a0bcd7780c887be8bdd6996812"),
    ),
}


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def copy_asset(source, destination, name, expected):
    complete = source / name
    if complete.is_file():
        parts = [complete]
    else:
        parts = sorted(source.glob(name + ".part[0-9][0-9]"))
        required = [name + f".part{i:02d}" for i in range(len(parts))]
        if not parts or [part.name for part in parts] != required:
            raise ValueError(f"Missing or unordered parts for {name}")
    with destination.open("wb") as target:
        for part in parts:
            with part.open("rb") as stream:
                shutil.copyfileobj(stream, target)
    if digest(destination) != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")


def extract_asset(path, destination):
    with ZipFile(path) as archive:
        for member in archive.infolist():
            name = PurePosixPath(member.filename)
            mode = member.external_attr >> 16
            if name.is_absolute() or ".." in name.parts or "\\" in member.filename:
                raise ValueError(f"Unsafe ZIP member {member.filename}")
            if stat.S_ISLNK(mode):
                raise ValueError(f"Unexpected symbolic link {member.filename}")
            if member.is_dir() or not name.parts:
                continue
            if name.parts[0] not in ("CODE", "CERTIFICATES", "OPTIONAL"):
                continue
            target = destination.joinpath(*name.parts)
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(member) as source, target.open("wb") as stream:
                shutil.copyfileobj(source, stream)


def prepare(source, workspace):
    if workspace.exists() and (not workspace.is_dir() or any(workspace.iterdir())):
        raise ValueError(f"Extraction directory must be empty: {workspace}")
    workspace.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=workspace.parent) as temporary:
        scratch = Path(temporary)
        staging = scratch / "payload"
        staging.mkdir()
        for cohort, archives in ASSETS.items():
            target = staging / cohort
            target.mkdir()
            for name, checksum in archives:
                asset = scratch / name
                copy_asset(source, asset, name, checksum)
                extract_asset(asset, target)
                asset.unlink()
                print(f"Verified and extracted {name}", flush=True)
        transfer_layers(staging)
        staging.rename(workspace)


def transfer_layers(workspace):
    # Compare the separately distributed geometry inputs where present and
    # supply the five layers to the 61--64 provenance check.
    def unpacked_hash(path):
        value = hashlib.sha256()
        with gzip.open(path, "rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                value.update(block)
        return value.hexdigest()

    names = [f"r4_s33_low{n}_templates.gz" for n in (34, 36, 38)]
    names += [f"r3_geom_{n}_templates.gz" for n in (40, 42)]
    for name in names:
        source = workspace / "25-48" / "CERTIFICATES" / name
        expected = unpacked_hash(source)
        for cohort in ("58", "59", "60", "61-64"):
            target = workspace / cohort / "CERTIFICATES" / name
            if target.exists():
                if unpacked_hash(target) != expected:
                    raise ValueError(f"Different template inventory: {target}")
            else:
                shutil.copyfile(source, target)
    # The 58 and 60 predecessor searches must use the same labelled cover.
    seed58 = workspace / "58" / "CERTIFICATES" / "r7_s60_horizon_51_seeds.txt"
    seed60 = workspace / "60" / "CERTIFICATES" / "r8_s60_old_51.txt"
    if seed58.read_bytes() != seed60.read_bytes():
        raise ValueError("The labelled predecessor lists for 58 and 60 differ")


def jobs_for(stage, depth, coordinates):
    if stage == "25-32":
        return "25-48", [("r2_replay_exact_25_32.sh", ())]
    if stage == "37-48":
        arguments = ("final",) if depth == "terminal" else ()
        return "25-48", [("r2_general_shadow_replay.sh", ()),
                         ("r3_replay_exact37_48.sh", arguments)]
    if stage == "width-ten":
        return "25-48", [("r4_replay_regular33_36.sh", ("all",))]
    if stage == "59":
        return "59", [("r6_general_s59_replay.sh", ())]
    if stage == "60":
        arguments = ("horizon-only",) if depth == "terminal" else ()
        return "60", [("r8_s60_full_replay.sh", arguments)]
    if stage == "61-64":
        arguments = ("full",) if depth == "reconstruct" else ()
        return "61-64", [("replay_61_64.sh", arguments)]
    # The 77-facet coordinate input is distributed by Firsching. Rebuilding
    # the selected marked systems does not require that independent input.
    full = depth == "reconstruct"
    vertices77 = ("--full", str(coordinates)) if coordinates else ("--marked",)
    return "58", [
        ("r8_general_s58_free32.sh", ("--rebuild",) if full else ()),
        ("r8_general_s58_min61.sh", ()),
        ("r8_general_s58_f34K32.sh", ()),
        ("r8_general_s58_nocross.sh", ()),
        ("r8_general_s58_min67.sh", ("--rebuild",) if full else ()),
        ("r8_general_s58_min70.sh", ("--rebuild",) if full else ()),
        ("r8_general_s58_after71.sh", ()),
        ("r9_general_s58_min76.sh", ("--full",) if full else ()),
        ("r8_general_s58_f75.sh", ("--full",) if full else ()),
        ("r9_general_s58_f77.sh", vertices77 if full else ()),
        ("r9_general_s58_e1.sh", ("--full",) if full else ()),
    ]


def replay(workspace, stage, depth, coordinates, only):
    cohort, commands = jobs_for(stage, depth, coordinates)
    if only is not None:
        commands = [(script, args) for script, args in commands
                    if script.removesuffix(".sh") == only]
        if not commands:
            raise ValueError(f"Unknown substage {only} for {stage}")
    logs = workspace / "logs" / stage / depth
    logs.mkdir(parents=True, exist_ok=True)
    for script, arguments in commands:
        output = logs / script.removesuffix(".sh")
        command = ["sh", "CODE/" + script, *arguments]
        print(f"Running {' '.join(command)}; output in {output}.log", flush=True)
        with output.with_suffix(".log").open("w") as log:
            subprocess.run(command, cwd=workspace / cohort, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        print(f"PASS {script}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--prepare", type=Path, metavar="ARTIFACT_DIRECTORY")
    group.add_argument("--run", choices=("25-32", "37-48", "width-ten", "58",
                                        "59", "60", "61-64"))
    parser.add_argument("--depth", choices=("terminal", "reconstruct"),
                        default="terminal")
    parser.add_argument("--coordinates", type=Path, metavar="FIRSCHING_XZ")
    parser.add_argument("--only", metavar="SCRIPT_WITHOUT_EXTENSION",
                        help="run one substage from the selected wrapper list")
    options = parser.parse_args()
    workspace = options.workspace.resolve()
    if options.prepare:
        if options.only or options.coordinates or options.depth != "terminal":
            parser.error("--only, --coordinates and --depth reconstruct require --run")
        prepare(options.prepare.resolve(), workspace)
    else:
        if options.coordinates and (options.run != "58" or options.depth != "reconstruct"):
            parser.error("--coordinates requires --run 58 --depth reconstruct")
        coordinates = options.coordinates.resolve() if options.coordinates else None
        replay(workspace, options.run, options.depth, coordinates, options.only)


if __name__ == "__main__":
    main()
