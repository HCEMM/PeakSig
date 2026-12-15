#!/usr/bin/env python3
"""Use either an unpacked example collection or its Zenodo ZIP."""

import argparse
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import tempfile
from zipfile import BadZipFile, ZipFile

from build_bedxp2 import apply_bed_manifest, track_name_from_path


COLLECTIONS = ("tcga_atac", "sclc_cell_line", "nci_60_cell_line", "fetal_lung")
EXAMPLE_CHROMSIZES = Path(__file__).resolve().parents[1] / "examples" / "hg38.main.chromsizes"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def collection_dir(root, dataset, cache):
    if dataset not in COLLECTIONS:
        raise ValueError(f"Unknown example collection: {dataset}")
    archive = root / f"{dataset}.zip"
    if not archive.is_file():
        source = root / dataset
        if not (source / "bed_files.txt").is_file():
            raise FileNotFoundError(f"Expected {archive} or {source}/bed_files.txt")
        return source

    cache.mkdir(parents=True, exist_ok=True)
    extracted = cache / f"{dataset}-{sha256(archive)}"
    if (extracted / "bed_files.txt").is_file():
        return extracted
    with tempfile.TemporaryDirectory(prefix=f".{dataset}-", dir=cache) as tmp:
        source = Path(tmp) / dataset
        source.mkdir()
        with ZipFile(archive) as zf:
            for entry in zf.infolist():
                member = PurePosixPath(entry.filename)
                if (
                    not member.parts or member.is_absolute() or ".." in member.parts
                    or "\\" in entry.filename
                ):
                    raise ValueError(f"Unsafe archive member in {archive.name}: {entry.filename}")
                if any(n == "__MACOSX" or n == ".DS_Store" or n.startswith("._") for n in member.parts):
                    continue
                if member.parts[0] != dataset or stat.S_ISLNK(entry.external_attr >> 16):
                    raise ValueError(f"Unexpected archive member in {archive.name}: {entry.filename}")
                target = source.joinpath(*member.parts[1:])
                if entry.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with zf.open(entry) as incoming, target.open("xb") as outgoing:
                        shutil.copyfileobj(incoming, outgoing)
        if not (source / "bed_files.txt").is_file():
            raise FileNotFoundError(f"{archive.name} has no {dataset}/bed_files.txt")
        try:
            os.rename(source, extracted)
        except OSError:
            if not (extracted / "bed_files.txt").is_file():
                raise
    return extracted


def input_files(source):
    paths = []
    for line in (source / "bed_files.txt").read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        relative = Path(line)
        absolute = (source / relative).resolve()
        if relative.is_absolute() or not absolute.is_relative_to(source.resolve()) or not absolute.is_file():
            raise ValueError(f"Missing or nonportable BED path in {source}/bed_files.txt: {line}")
        paths.append(absolute)
    tracks = [(track_name_from_path(str(p)), str(p)) for p in paths]
    pairing = source / "bed_manifest.csv"
    if pairing.is_file():
        tracks = apply_bed_manifest(tracks, pairing, root=source)
    if len(set(paths)) != len(paths):
        raise ValueError(f"Duplicate BED files in {source}/bed_files.txt")
    names = [name for name, _ in tracks]
    if not names or len(set(names)) != len(names):
        raise ValueError(f"Expected nonempty, unique track names in {source}/bed_files.txt")
    expected = {(str(i), name) for i, name in enumerate(names)}
    for kind in ("tracks", "metadata", "annotation"):
        with (source / f"{kind}.csv").open(newline="", encoding="utf-8-sig") as handle:
            actual = [(row.get("track_id"), row.get("track_name")) for row in csv.DictReader(handle)]
        if len(actual) != len(expected) or set(actual) != expected:
            raise ValueError(f"{source}/{kind}.csv does not match BED list track IDs and names")
    return paths


def example_chromsizes(source=None):
    """Return the release chromosome sizes for every example collection."""
    if not EXAMPLE_CHROMSIZES.is_file():
        raise FileNotFoundError(f"Missing bundled example chromosome sizes: {EXAMPLE_CHROMSIZES}")
    if source is not None:
        supplied = source / EXAMPLE_CHROMSIZES.name
        if supplied.is_file() and supplied.read_text(encoding="utf-8").split() != (
            EXAMPLE_CHROMSIZES.read_text(encoding="utf-8").split()
        ):
            raise ValueError(f"{supplied} does not match the bundled 24-chromosome hg38 sizes")
    return EXAMPLE_CHROMSIZES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("dataset", choices=COLLECTIONS)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    try:
        source = collection_dir(args.root.resolve(), args.dataset, args.cache.resolve())
        input_files(source)
        example_chromsizes(source)
    except (OSError, ValueError, BadZipFile) as exc:
        parser.error(str(exc))
    print(source)


if __name__ == "__main__":
    main()
