#!/usr/bin/env python3
"""Compare Rust output with a corrected Pilon 1.24 JAR on random genomes, reads and options.

Each seed fully determines one case, so a failure is replayed with --seeds SEED.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from random import Random
import shutil
import subprocess
from tempfile import mkdtemp
import time

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def random_bases(rng, length):
    return "".join(rng.choices("ACGT", k=length))


def truth_sequence(rng, length):
    pieces, total = [], 0
    while total < length:
        if pieces and rng.random() < 0.15:
            piece = rng.choice(pieces)[:rng.randint(20, 300)]
        elif rng.random() < 0.1:
            piece = random_bases(rng, rng.randint(1, 6)) * rng.randint(5, 30)
        else:
            piece = random_bases(rng, rng.randint(100, 900))
        pieces.append(piece)
        total += len(piece)
    return "".join(pieces)[:length]


def draft_blocks(rng, truth):
    """Mutate the truth into a draft; return the draft and (truth, draft, length) aligned blocks."""
    draft, blocks, t, d = [], [], 0, 0
    rate = rng.choice([0.0005, 0.002, 0.006])
    while t < len(truth):
        run = min(len(truth) - t, max(1, int(rng.expovariate(rate))))
        draft.append(truth[t:t + run])
        blocks.append((t, d, run))
        t, d = t + run, d + run
        if t >= len(truth):
            break
        kind = rng.random()
        if kind < 0.5:
            draft.append(rng.choice("ACGT"))
            blocks.append((t, d, 1))
            t, d = t + 1, d + 1
        elif kind < 0.7:
            t += rng.choice([1, 1, 2, 3, 8, 60])
        elif kind < 0.9:
            extra = random_bases(rng, rng.choice([1, 1, 2, 3, 8, 60]))
            draft.append(extra)
            d += len(extra)
        elif kind < 0.96:
            gap = rng.choice([1, 10, 25, 100])
            draft.append("N" * gap)
            t, d = t + rng.randint(0, gap * 2), d + gap
        else:
            draft.append(rng.choice("RYKMSW"))
            blocks.append((t, d, 1))
            t, d = t + 1, d + 1
    sequence = "".join(draft)
    if rng.random() < 0.2:
        start = rng.randrange(max(1, len(sequence)))
        sequence = sequence[:start] + sequence[start:start + 200].lower() + sequence[start + 200:]
    return sequence, blocks


def align(blocks, start, end):
    """Project truth[start:end] to the draft; return (position, CIGAR ops) or None."""
    ops, position, truth_at, draft_at = [], None, start, None
    for t, d, length in blocks:
        low, high = max(t, start), min(t + length, end)
        if low >= high:
            continue
        offset = d + low - t
        if position is None:
            position = offset
            if low > start:
                ops.append([low - start, "S"])
        else:
            if low > truth_at:
                ops.append([low - truth_at, "I"])
            if offset > draft_at:
                ops.append([offset - draft_at, "D"])
        if ops and ops[-1][1] == "M":
            ops[-1][0] += high - low
        else:
            ops.append([high - low, "M"])
        truth_at, draft_at = high, offset + high - low
    if position is None:
        return None
    if truth_at < end:
        ops.append([end - truth_at, "S"])
    return position, ops


def read_errors(rng, sequence, rate):
    return "".join(rng.choice("ACGTN") if rng.random() < rate else base for base in sequence)


def make_reads(rng, contigs, paired, records, prefix):
    length = rng.choice([50, 76, 101, 150])
    depth = rng.choice([4, 12, 25, 40])
    error = rng.choice([0, 0.002, 0.01])
    minus_rf = rng.random() < 0.2
    serial = 0
    for name, truth, _, blocks in contigs:
        if len(truth) < length:
            continue
        if rng.random() < 0.1:
            continue
        for _ in range(depth * len(truth) // length // (2 if paired else 1)):
            serial += 1
            read_name = f"{prefix}{serial}"
            insert = min(len(truth), max(length, int(rng.gauss(300, 30)))) if paired else length
            start = rng.randint(0, len(truth) - insert)
            ends = [(start, start + length)]
            if paired:
                ends.append((start + insert - length, start + insert))
            mates = []
            for index, (low, high) in enumerate(ends):
                sequence = read_errors(rng, truth[low:high], error)
                quality = "".join(chr(33 + rng.choice([2, 12, 25, 37, 40])) for _ in sequence)
                if rng.random() < 0.01:
                    quality = "*"
                placed = align(blocks, low, high) if rng.random() > 0.02 else None
                reverse = (index == 1) != minus_rf if paired else rng.random() < 0.5
                mates.append([sequence, quality, placed, reverse])
            for index, (sequence, quality, placed, reverse) in enumerate(mates):
                flag = 0
                fields = ["*", 0, 0]
                if paired:
                    mate = mates[1 - index]
                    flag |= 1 | (64 if index == 0 else 128)
                    flag |= (8 if mate[2] is None else 0) | (32 if mate[3] and mate[2] else 0)
                    if placed and mate[2]:
                        flag |= 2 if rng.random() < 0.97 else 0
                        left = min(placed[0], mate[2][0])
                        right = max(p + sum(n for n, op in ops if op in "MD") for p, ops in (placed, mate[2]))
                        fields = ["=", mate[2][0] + 1, (right - left) * (1 if index == 0 else -1)]
                    elif mate[2]:
                        fields = ["=", mate[2][0] + 1, 0]
                if rng.random() < 0.01:
                    flag |= rng.choice([256, 512, 1024, 2048])
                if placed:
                    flag |= 16 if reverse else 0
                    cigar = "".join(f"{n}{op}" for n, op in placed[1])
                    mapq = rng.choice([0, 10, 60, 60, 60, 60])
                    place = [name, placed[0] + 1, mapq, cigar]
                elif paired and mates[1 - index][2]:
                    flag |= 4
                    place = [name, mates[1 - index][2][0] + 1, 0, "*"]
                else:
                    flag |= 4
                    place = ["*", 0, 0, "*"]
                    fields = ["*", 0, 0] if not (paired and placed) else fields
                row = [read_name, flag, *place, *fields, sequence, quality]
                records.append("\t".join(map(str, row)))


def make_case(rng, work):
    contigs = []
    for index in range(rng.choice([1, 1, 2, 3])):
        truth = truth_sequence(rng, rng.choice([30, 200, 1500, 4000, 8000]))
        sequence, blocks = draft_blocks(rng, truth)
        if sequence:
            contigs.append((f"ctg{index}", truth, sequence, blocks))
    fasta = work / "ref.fa"
    width = rng.choice([60, 80, 100000])
    with fasta.open("w", encoding="ascii") as out:
        for name, _, sequence, _ in contigs:
            out.write(f">{name}{rng.choice(['', ' some description'])}\n")
            for start in range(0, len(sequence), width):
                out.write(sequence[start:start + width] + "\n")
    args = ["--genome", fasta]
    for index in range(rng.choice([1, 1, 2])):
        kind = rng.choice(["--frags", "--frags", "--bam", "--jumps", "--unpaired", "--nanopore", "--pacbio"])
        records = []
        make_reads(rng, contigs, kind in {"--frags", "--bam", "--jumps"}, records, f"lib{index}_")
        sam, bam = work / f"{index}.sam", work / f"{index}.bam"
        with sam.open("w", encoding="ascii", newline="\n") as out:
            out.write("@HD\tVN:1.6\tSO:unsorted\n")
            for name, _, sequence, _ in contigs:
                out.write(f"@SQ\tSN:{name}\tLN:{len(sequence)}\n")
            out.writelines(record + "\n" for record in records)
        subprocess.run(["samtools", "sort", "-o", bam, sam], check=True, capture_output=True)
        subprocess.run(["samtools", "index", bam], check=True, capture_output=True)
        args += [kind, bam]
    args += ["--fix", rng.choice(["all", "all", "bases", "snps", "indels", "gaps", "local", "none", "all,amb",
                                  "all,breaks", "bases,amb", "all,novel"])]
    for option in ["--changes", "--vcf", "--tracks"]:
        if rng.random() < 0.8:
            args.append(option)
    for option in ["--diploid", "--iupac", "--vcfqe", "--nostrays", "--duplicates", "--nonpf"]:
        if rng.random() < 0.15:
            args.append(option)
    if rng.random() < 0.1:
        args.append("--variant")
    for option, values in {"--mindepth": ["0.1", "0.5", "3", "10"], "--minmq": ["1", "20", "60"],
                           "--minqual": ["3", "20"], "--chunksize": ["300", "900", "2500"], "--flank": ["0", "5", "25"],
                           "--K": ["21", "31", "63"], "--gapmargin": ["500", "20000"], "--mingap": ["1", "30"],
                           "--defaultqual": ["5", "30"]}.items():
        if rng.random() < 0.2:
            args += [option, rng.choice(values)]
    return args


def run(command, args, directory):
    directory.mkdir()
    with (directory / "run.log").open("wb") as log:
        return subprocess.run(command + args, cwd=directory, stdout=log, stderr=subprocess.STDOUT).returncode


def read_output(path):
    """Read a file. In logs, skip where the VCF is written, as the port does it earlier."""
    data = path.read_bytes()
    if path.name != "run.log":
        return data
    lines = data.splitlines(keepends=True)
    return b"".join(line for line in lines if not (line.startswith(b"Writing ") and b" VCF to " in line))


def run_seed(java, rust, root, seed, compare_logs):
    work = root / str(seed)
    work.mkdir()
    args = make_case(Random(seed), work)
    (work / "args").write_text(" ".join(map(str, args)) + "\n")
    codes = run(java, args, work / "java"), run(rust, args, work / "rust")
    problems = []
    if (codes[0] == 0) != (codes[1] == 0):
        problems.append(f"exit codes java={codes[0]} rust={codes[1]}")
    elif codes[0] == 0:
        files = [{p.name: read_output(p) for p in (work / side).iterdir() if compare_logs or p.name != "run.log"}
                 for side in ("java", "rust")]
        problems += [name for name in sorted(files[0].keys() | files[1].keys())
                     if files[0].get(name) != files[1].get(name)]
    if not problems:
        shutil.rmtree(work)
    return problems, codes[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("rust", type=Path)
    parser.add_argument("--jobs", type=int, default=4, help="cases to run at once (each JVM may use 1 GB)")
    parser.add_argument("--seconds", type=float, default=50, help="stop starting new cases after this time")
    parser.add_argument("--first-seed", type=int, default=0)
    parser.add_argument("--seeds", type=int, nargs="*", help="run exactly these seeds")
    parser.add_argument("--logs", action="store_true", help="also compare the console logs")
    options = parser.parse_args()
    java = ["java", "-Duser.language=en", "-Duser.country=US", "-Xmx1g", "-jar", options.jar.resolve()]
    rust = [options.rust.resolve()]
    root = Path(mkdtemp(prefix="pilon-fuzz-"))
    deadline = time.monotonic() + options.seconds
    seeds = iter(options.seeds) if options.seeds else iter(range(options.first_seed, 10 ** 9))
    results = {}

    def worker():
        # A generator is not thread safe, but next() on list and range iterators is atomic in CPython.
        while options.seeds or time.monotonic() < deadline:
            seed = next(seeds, None)
            if seed is None:
                return
            results[seed] = run_seed(java, rust, root, seed, options.logs)

    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        for future in [pool.submit(worker) for _ in range(options.jobs)]:
            future.result()
    failures = {seed: problems for seed, (problems, _) in sorted(results.items()) if problems}
    rejected = sum(code != 0 for _, code in results.values())
    for seed, problems in failures.items():
        print(f"seed {seed}: {', '.join(problems)}")
    print(f"{len(results)} cases, {len(failures)} differ, upstream itself failed on {rejected}")
    if failures:
        print(f"The cases that differ are in {root}")
    else:
        root.rmdir()
    raise SystemExit(bool(failures))


if __name__ == "__main__":
    main()
