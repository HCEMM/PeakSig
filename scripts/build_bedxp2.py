#!/usr/bin/env python3

import os
import glob
import gzip
import shutil
import struct
import argparse
import csv
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

MAGIC = b"BEDXP2B\x00"
VERSION = 1

# Header:
# magic[8]
# version u32
# header_size u32
# bin_size u32
# reserved0 u32
# n_chroms u32
# n_tracks u32
# universe_bins_total u64
# chrom_table_offset u64
# track_table_offset u64
# string_table_offset u64
# data_offset u64
# reserved1 u64
# reserved2 u64
FILE_HEADER_STRUCT = struct.Struct("<8sIIIIIIQQQQQQQ")

# name_offset u64
# name_len u32
# chrom_id u32
# chrom_len u64
# n_bins_chr u64
# n_occupied_bins u64
# n_postings u64
# bin_keys_offset u64
# offsets_offset u64
# postings_offset u64
CHROM_META_STRUCT = struct.Struct("<QIIQQQQQQQ")

# name_offset u64
# name_len u32
# track_id u32
# n_bins_total u64
# n_intervals_input u64
# n_intervals_kept u64
# reserved0 u64 -> exact_offset
# reserved1 u64 -> exact_length
TRACK_META_STRUCT = struct.Struct("<QIIQQQQQ")

U32_STRUCT = struct.Struct("<I")
U64_STRUCT = struct.Struct("<Q")
PAIR_STRUCT = struct.Struct("<II")        # (bin_id, track_id)
INTERVAL_STRUCT = struct.Struct("<II")    # (start, end)
EXACT_CHROM_HEADER_STRUCT = struct.Struct("<II")  # (chrom_id, n_intervals)
EXACT_TRACK_HEADER_STRUCT = struct.Struct("<I")   # n_chroms_present


def align8(x: int) -> int:
    return (x + 7) & ~7


def open_maybe_gzip(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def parse_chromsizes(chromsizes_path: str) -> List[Tuple[str, int]]:
    chroms = []
    with open(chromsizes_path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            chrom = parts[0]
            try:
                chrom_len = int(parts[1])
            except ValueError:
                continue
            if chrom_len <= 0:
                continue
            chroms.append((chrom, chrom_len))

    if not chroms:
        raise ValueError("No valid chromosomes found in chromsizes file")

    return chroms


def track_name_from_path(path: str) -> str:
    name = os.path.basename(path)
    for suffix in [
        ".bed.gz",
        ".narrowPeak.gz",
        ".broadPeak.gz",
        ".bed",
        ".narrowPeak",
        ".broadPeak",
        ".gz",
    ]:
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def collect_bed_inputs(beds=None, bed_list=None) -> List[Tuple[str, str]]:
    paths = []

    if beds:
        for entry in beds:
            if any(c in entry for c in "*?[]"):
                paths.extend(sorted(glob.glob(entry)))
            else:
                paths.append(entry)

    if bed_list:
        with open(bed_list, "rt") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                paths.append(line)

    if not paths:
        raise ValueError("No BED files provided")

    seen = set()
    unique_paths = []
    for p in paths:
        if p not in seen:
            unique_paths.append(p)
            seen.add(p)

    missing = [p for p in unique_paths if not os.path.exists(p)]
    if missing:
        msg = "\n".join(missing[:20])
        if len(missing) > 20:
            msg += f"\n... and {len(missing) - 20} more"
        raise FileNotFoundError(f"Some BED files do not exist:\n{msg}")

    return [(track_name_from_path(p), p) for p in unique_paths]


def apply_bed_manifest(tracks, manifest_path, root="."):
    """Keep the original track names when exported BED filenames differ."""
    with open(manifest_path, newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != len(tracks):
        raise ValueError(f"{manifest_path} must describe every BED file exactly once")
    named_tracks = []
    for i, (row, (_, path)) in enumerate(zip(rows, tracks)):
        if (
            row.get("track_id") != str(i)
            or not row.get("bed_file")
            or os.path.realpath(os.path.join(root, row["bed_file"])) != os.path.realpath(path)
            or not row.get("track_name", "").strip()
        ):
            raise ValueError(f"{manifest_path} does not match BED list entry {i}: {path}")
        named_tracks.append((row["track_name"], path))
    if len({name for name, _ in named_tracks}) != len(named_tracks):
        raise ValueError(f"{manifest_path} must use unique track names")
    return named_tracks


class StringTableBuilder:
    def __init__(self):
        self.buf = bytearray()

    def add(self, s: str) -> Tuple[int, int]:
        b = s.encode("utf-8")
        off = len(self.buf)
        self.buf.extend(b)
        return off, len(b)

    def bytes(self) -> bytes:
        return bytes(self.buf)


def process_track_worker(args):
    """
    Stream one BED track and create:
    - worker-local per-chrom bin-pair temp files: (bin_id, track_id)
    - worker-local exact interval file for this track

    Keeps only per-track state in memory.
    """
    (
        track_id,
        track_name,
        bed_path,
        chrom_to_len,
        chrom_to_id,
        bin_size,
        worker_tmp_dir,
    ) = args

    n_input = 0
    n_kept = 0

    # Per-track temporary memory only
    chrom_bin_sets = {}          # chrom_id -> set(bin_id)
    chrom_intervals = {}         # chrom_id -> list[(start, end)]

    with open_maybe_gzip(bed_path) as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue

            chrom = parts[0]
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue

            n_input += 1

            if chrom not in chrom_to_len:
                continue

            chrom_len = chrom_to_len[chrom]

            if end <= 0 or start >= chrom_len:
                continue

            if start < 0:
                start = 0
            if end > chrom_len:
                end = chrom_len

            if end <= start:
                continue

            n_kept += 1

            chrom_id = chrom_to_id[chrom]

            # exact intervals
            ivs = chrom_intervals.get(chrom_id)
            if ivs is None:
                ivs = []
                chrom_intervals[chrom_id] = ivs
            ivs.append((start, end))

            # bins
            s = chrom_bin_sets.get(chrom_id)
            if s is None:
                s = set()
                chrom_bin_sets[chrom_id] = s

            b0 = start // bin_size
            b1 = (end - 1) // bin_size
            s.update(range(b0, b1 + 1))

    # Write worker-local bin pair files
    n_bins_total = 0
    chrom_counts = {}

    for chrom_id, bin_set in chrom_bin_sets.items():
        bins = sorted(bin_set)
        n_bins_total += len(bins)
        chrom_counts[chrom_id] = len(bins)

        tmp_path = os.path.join(worker_tmp_dir, f"track{track_id}.chr{chrom_id}.pairs.bin")
        with open(tmp_path, "wb") as out:
            for b in bins:
                out.write(PAIR_STRUCT.pack(b, track_id))

    # Sort exact intervals per chromosome and write one exact block file for the track
    exact_tmp_path = os.path.join(worker_tmp_dir, f"track{track_id}.exact.bin")
    with open(exact_tmp_path, "wb") as out:
        chrom_ids_present = sorted(chrom_intervals.keys())
        out.write(EXACT_TRACK_HEADER_STRUCT.pack(len(chrom_ids_present)))

        for chrom_id in chrom_ids_present:
            ivs = chrom_intervals[chrom_id]
            ivs.sort()  # sort by (start, end)
            out.write(EXACT_CHROM_HEADER_STRUCT.pack(chrom_id, len(ivs)))
            for start, end in ivs:
                out.write(INTERVAL_STRUCT.pack(start, end))

    return {
        "track_id": track_id,
        "track_name": track_name,
        "bed_path": bed_path,
        "n_input": n_input,
        "n_kept": n_kept,
        "n_bins_total": n_bins_total,
        "chrom_counts": chrom_counts,
        "exact_tmp_path": exact_tmp_path,
    }


def merge_worker_binpair_files_into_chrom_files(worker_tmp_dir: str, chrom_pair_paths: Dict[int, str]):
    files = os.listdir(worker_tmp_dir)
    for fname in files:
        if not fname.endswith(".pairs.bin"):
            continue

        full_path = os.path.join(worker_tmp_dir, fname)

        try:
            chrom_part = fname.split(".")[1]   # chr{chrom_id}
            chrom_id = int(chrom_part.replace("chr", ""))
        except Exception:
            raise RuntimeError(f"Unexpected temp filename format: {fname}")

        if chrom_id not in chrom_pair_paths:
            raise RuntimeError(f"Unexpected chromosome id in temp file: {fname}")

        with open(full_path, "rb") as src, open(chrom_pair_paths[chrom_id], "ab") as dst:
            shutil.copyfileobj(src, dst)

        os.remove(full_path)


def read_bin_track_pairs_from_file(path: str) -> List[Tuple[int, int]]:
    file_size = os.path.getsize(path)
    if file_size == 0:
        return []

    if file_size % PAIR_STRUCT.size != 0:
        raise RuntimeError(f"Corrupt pair file size for {path}")

    n = file_size // PAIR_STRUCT.size
    pairs = []

    with open(path, "rb") as fh:
        data = fh.read()

    off = 0
    for _ in range(n):
        b, tid = PAIR_STRUCT.unpack_from(data, off)
        pairs.append((b, tid))
        off += PAIR_STRUCT.size

    return pairs


def build_csr_for_chrom_from_pair_file(path: str):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return [], [0], []

    pairs = read_bin_track_pairs_from_file(path)
    pairs.sort()

    bin_keys = []
    offsets = [0]
    postings = []

    current_bin = None
    current_tracks = []

    def flush_current():
        nonlocal current_bin, current_tracks, bin_keys, offsets, postings
        if current_bin is None:
            return

        dedup_tracks = []
        prev = None
        for tid in current_tracks:
            if prev is None or tid != prev:
                dedup_tracks.append(tid)
            prev = tid

        bin_keys.append(current_bin)
        postings.extend(dedup_tracks)
        offsets.append(len(postings))

    for b, tid in pairs:
        if current_bin is None:
            current_bin = b
            current_tracks = [tid]
        elif b == current_bin:
            current_tracks.append(tid)
        else:
            flush_current()
            current_bin = b
            current_tracks = [tid]

    flush_current()
    return bin_keys, offsets, postings


def build_bedxp2_full_mt(
    tracks: List[Tuple[str, str]],
    chromsizes_path: str,
    out_path: str,
    bin_size: int,
    threads: int = 1,
    keep_temp: bool = False,
):
    if bin_size <= 0:
        raise ValueError("bin_size must be > 0")
    if threads <= 0:
        raise ValueError("threads must be > 0")

    chroms = parse_chromsizes(chromsizes_path)
    chrom_to_id = {chrom: i for i, (chrom, _) in enumerate(chroms)}
    chrom_to_len = {chrom: chrom_len for chrom, chrom_len in chroms}
    n_bins_chr = {
        chrom: (chrom_len + bin_size - 1) // bin_size
        for chrom, chrom_len in chroms
    }
    universe_bins_total = sum(n_bins_chr.values())

    n_chroms = len(chroms)
    n_tracks = len(tracks)

    print(f"[INFO] Building full .bedxp2 (bins + exact intervals)")
    print(f"[INFO] Tracks: {n_tracks}")
    print(f"[INFO] Chromosomes: {n_chroms}")
    print(f"[INFO] Bin size: {bin_size}")
    print(f"[INFO] Universe bins total: {universe_bins_total}")
    print(f"[INFO] Threads: {threads}")

    track_n_bins_total = [0] * n_tracks
    track_n_intervals_input = [0] * n_tracks
    track_n_intervals_kept = [0] * n_tracks
    track_exact_tmp_paths = [None] * n_tracks

    base_tmp_dir = tempfile.mkdtemp(prefix="bedxp2_full_build_")
    workers_tmp_dir = os.path.join(base_tmp_dir, "workers")
    chrom_tmp_dir = os.path.join(base_tmp_dir, "chroms")
    os.makedirs(workers_tmp_dir, exist_ok=True)
    os.makedirs(chrom_tmp_dir, exist_ok=True)

    chrom_pair_paths = {
        chrom_id: os.path.join(chrom_tmp_dir, f"chr{chrom_id}.pairs.bin")
        for chrom_id in range(n_chroms)
    }

    try:
        worker_args = []
        for track_id, (track_name, bed_path) in enumerate(tracks):
            worker_tmp_dir = os.path.join(workers_tmp_dir, f"track_{track_id}")
            os.makedirs(worker_tmp_dir, exist_ok=True)

            worker_args.append((
                track_id,
                track_name,
                bed_path,
                chrom_to_len,
                chrom_to_id,
                bin_size,
                worker_tmp_dir,
            ))

        if threads == 1:
            results = []
            for i, arg in enumerate(worker_args, 1):
                res = process_track_worker(arg)
                results.append(res)
                print(
                    f"[INFO] Finished track {i}/{n_tracks}: {res['track_name']} "
                    f"(input={res['n_input']}, kept={res['n_kept']}, bins={res['n_bins_total']})"
                )
        else:
            results = []
            with ProcessPoolExecutor(max_workers=threads) as ex:
                futures = [ex.submit(process_track_worker, arg) for arg in worker_args]
                for i, fut in enumerate(as_completed(futures), 1):
                    res = fut.result()
                    results.append(res)
                    print(
                        f"[INFO] Finished track {i}/{n_tracks}: {res['track_name']} "
                        f"(input={res['n_input']}, kept={res['n_kept']}, bins={res['n_bins_total']})"
                    )

        # Collect metadata, merge binpair files, keep exact temp file paths
        for res in results:
            track_id = res["track_id"]
            track_n_bins_total[track_id] = res["n_bins_total"]
            track_n_intervals_input[track_id] = res["n_input"]
            track_n_intervals_kept[track_id] = res["n_kept"]
            track_exact_tmp_paths[track_id] = res["exact_tmp_path"]

            worker_tmp_dir = os.path.dirname(res["exact_tmp_path"])
            merge_worker_binpair_files_into_chrom_files(worker_tmp_dir, chrom_pair_paths)

        # Build chromosome CSR blocks one chromosome at a time
        chrom_blocks = []
        for chrom_id, (chrom_name, _chrom_len) in enumerate(chroms):
            pair_path = chrom_pair_paths[chrom_id]
            print(f"[INFO] Inverting chromosome {chrom_name} from {pair_path}")

            bin_keys, offsets, postings = build_csr_for_chrom_from_pair_file(pair_path)
            chrom_blocks.append({
                "bin_keys": bin_keys,
                "offsets": offsets,
                "postings": postings,
            })

            if not keep_temp and os.path.exists(pair_path):
                os.remove(pair_path)

        # Build string table
        st = StringTableBuilder()

        chrom_name_refs = []
        for chrom_name, _ in chroms:
            chrom_name_refs.append(st.add(chrom_name))

        track_name_refs = []
        for track_name, _ in tracks:
            track_name_refs.append(st.add(track_name))

        string_blob = st.bytes()

        # Phase 1 layout: header + tables + string table + binned data
        header_size = FILE_HEADER_STRUCT.size
        chrom_table_offset = header_size
        chrom_table_size = n_chroms * CHROM_META_STRUCT.size
        track_table_offset = chrom_table_offset + chrom_table_size
        track_table_size = n_tracks * TRACK_META_STRUCT.size
        string_table_offset = track_table_offset + track_table_size
        string_table_size = len(string_blob)
        data_offset = align8(string_table_offset + string_table_size)

        chrom_meta_records = []
        current_data_offset = data_offset

        for chrom_id, (chrom_name, chrom_len) in enumerate(chroms):
            block = chrom_blocks[chrom_id]

            n_occupied_bins = len(block["bin_keys"])
            n_postings = len(block["postings"])

            bin_keys_offset = current_data_offset
            bin_keys_nbytes = n_occupied_bins * 4
            current_data_offset = align8(bin_keys_offset + bin_keys_nbytes)

            offsets_offset = current_data_offset
            offsets_nbytes = (n_occupied_bins + 1) * 8
            current_data_offset = align8(offsets_offset + offsets_nbytes)

            postings_offset = current_data_offset
            postings_nbytes = n_postings * 4
            current_data_offset = align8(postings_offset + postings_nbytes)

            chrom_meta_records.append({
                "name_offset": chrom_name_refs[chrom_id][0],
                "name_len": chrom_name_refs[chrom_id][1],
                "chrom_id": chrom_id,
                "chrom_len": chrom_len,
                "n_bins_chr": n_bins_chr[chrom_name],
                "n_occupied_bins": n_occupied_bins,
                "n_postings": n_postings,
                "bin_keys_offset": bin_keys_offset,
                "offsets_offset": offsets_offset,
                "postings_offset": postings_offset,
            })

        # Exact interval blocks start after all chromosome binned blocks
        exact_blocks_start = current_data_offset
        exact_meta = []

        for track_id in range(n_tracks):
            exact_tmp_path = track_exact_tmp_paths[track_id]
            if exact_tmp_path is None:
                raise RuntimeError(f"Missing exact temp path for track {track_id}")

            exact_len = os.path.getsize(exact_tmp_path)
            exact_offset = current_data_offset
            current_data_offset = align8(exact_offset + exact_len)

            exact_meta.append({
                "exact_offset": exact_offset,
                "exact_length": exact_len,
            })

        track_meta_records = []
        for track_id, (track_name, _bed_path) in enumerate(tracks):
            track_meta_records.append({
                "name_offset": track_name_refs[track_id][0],
                "name_len": track_name_refs[track_id][1],
                "track_id": track_id,
                "n_bins_total": track_n_bins_total[track_id],
                "n_intervals_input": track_n_intervals_input[track_id],
                "n_intervals_kept": track_n_intervals_kept[track_id],
                "reserved0": exact_meta[track_id]["exact_offset"],
                "reserved1": exact_meta[track_id]["exact_length"],
            })

        # Write final file
        with open(out_path, "wb") as out:
            header = FILE_HEADER_STRUCT.pack(
                MAGIC,
                VERSION,
                FILE_HEADER_STRUCT.size,
                bin_size,
                0,
                n_chroms,
                n_tracks,
                universe_bins_total,
                chrom_table_offset,
                track_table_offset,
                string_table_offset,
                data_offset,
                0,
                0,
            )
            out.write(header)

            for rec in chrom_meta_records:
                out.write(CHROM_META_STRUCT.pack(
                    rec["name_offset"],
                    rec["name_len"],
                    rec["chrom_id"],
                    rec["chrom_len"],
                    rec["n_bins_chr"],
                    rec["n_occupied_bins"],
                    rec["n_postings"],
                    rec["bin_keys_offset"],
                    rec["offsets_offset"],
                    rec["postings_offset"],
                ))

            for rec in track_meta_records:
                out.write(TRACK_META_STRUCT.pack(
                    rec["name_offset"],
                    rec["name_len"],
                    rec["track_id"],
                    rec["n_bins_total"],
                    rec["n_intervals_input"],
                    rec["n_intervals_kept"],
                    rec["reserved0"],   # exact_offset
                    rec["reserved1"],   # exact_length
                ))

            out.write(string_blob)

            pos = out.tell()
            if pos > data_offset:
                raise RuntimeError(f"Internal offset error: current pos {pos} > data_offset {data_offset}")
            if pos < data_offset:
                out.write(b"\x00" * (data_offset - pos))

            # Write binned chromosome blocks
            for chrom_id, block in enumerate(chrom_blocks):
                meta = chrom_meta_records[chrom_id]

                if out.tell() != meta["bin_keys_offset"]:
                    raise RuntimeError(
                        f"bin_keys offset mismatch for chrom {chrom_id}: "
                        f"{out.tell()} != {meta['bin_keys_offset']}"
                    )
                for b in block["bin_keys"]:
                    out.write(U32_STRUCT.pack(b))
                pos = out.tell()
                out.write(b"\x00" * (align8(pos) - pos))

                if out.tell() != meta["offsets_offset"]:
                    raise RuntimeError(
                        f"offsets offset mismatch for chrom {chrom_id}: "
                        f"{out.tell()} != {meta['offsets_offset']}"
                    )
                for off in block["offsets"]:
                    out.write(U64_STRUCT.pack(off))
                pos = out.tell()
                out.write(b"\x00" * (align8(pos) - pos))

                if out.tell() != meta["postings_offset"]:
                    raise RuntimeError(
                        f"postings offset mismatch for chrom {chrom_id}: "
                        f"{out.tell()} != {meta['postings_offset']}"
                    )
                for tid in block["postings"]:
                    out.write(U32_STRUCT.pack(tid))
                pos = out.tell()
                out.write(b"\x00" * (align8(pos) - pos))

            # Write exact track blocks
            if out.tell() != exact_blocks_start:
                raise RuntimeError(
                    f"exact block start mismatch: {out.tell()} != {exact_blocks_start}"
                )

            for track_id in range(n_tracks):
                exact_tmp_path = track_exact_tmp_paths[track_id]
                meta = exact_meta[track_id]

                if out.tell() != meta["exact_offset"]:
                    raise RuntimeError(
                        f"exact offset mismatch for track {track_id}: "
                        f"{out.tell()} != {meta['exact_offset']}"
                    )

                with open(exact_tmp_path, "rb") as src:
                    shutil.copyfileobj(src, out)

                pos = out.tell()
                if pos != meta["exact_offset"] + meta["exact_length"]:
                    raise RuntimeError(
                        f"exact length mismatch for track {track_id}: "
                        f"{pos - meta['exact_offset']} != {meta['exact_length']}"
                    )

                out.write(b"\x00" * (align8(pos) - pos))

        print(f"[INFO] Wrote {out_path}")

    finally:
        if keep_temp:
            print(f"[INFO] Kept temp directory: {base_tmp_dir}")
        else:
            shutil.rmtree(base_tmp_dir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(
        description="Build .bedxp2 database with binned index + exact intervals"
    )

    ap.add_argument(
        "--beds",
        nargs="+",
        help="BED files or glob patterns"
    )
    ap.add_argument(
        "--bed-list",
        help="Text file containing BED paths, one per line"
    )
    ap.add_argument(
        "--bed-manifest",
        help="Optional CSV with track_id, track_name and bed_file in the same order as the BED list"
    )
    ap.add_argument(
        "--chromsizes",
        required=True,
        help="Chromsizes file, e.g. hg38.main.chromsizes"
    )
    ap.add_argument(
        "--bin-size",
        required=True,
        type=int,
        help="Bin size in bp"
    )
    ap.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker processes"
    )
    ap.add_argument(
        "--out",
        required=True,
        help="Output .bedxp2 file"
    )
    ap.add_argument(
        "--keep-temp",
        action="store_true",
        help="Keep temporary files for debugging"
    )

    args = ap.parse_args()

    if not args.beds and not args.bed_list:
        ap.error("Provide either --beds and/or --bed-list")

    tracks = collect_bed_inputs(args.beds, args.bed_list)
    if args.bed_manifest:
        try:
            tracks = apply_bed_manifest(tracks, args.bed_manifest)
        except (OSError, ValueError) as exc:
            ap.error(str(exc))
    print(f"[INFO] Collected {len(tracks)} BED tracks")

    build_bedxp2_full_mt(
        tracks=tracks,
        chromsizes_path=args.chromsizes,
        out_path=args.out,
        bin_size=args.bin_size,
        threads=args.threads,
        keep_temp=args.keep_temp,
    )


if __name__ == "__main__":
    main()
