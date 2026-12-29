#!/usr/bin/env python3
"""Compare Rust output with Pilon 1.24, built with the fixes in upstream_fixes.patch."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import difflib
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


def replace_base(sequence, offset):
    base = "C" if sequence[offset] == "A" else "A"
    return sequence[:offset] + base + sequence[offset + 1:]


def sam_record(name, flag, start, cigar, sequence, mate=0, insert=0, quality=None):
    chrom = "ctg" if start else "*"
    mapq = 60 if start else 0
    mate_chrom = "=" if mate else "*"
    if quality is None:
        quality = "I" * len(sequence)
    return (
        f"{name}\t{flag}\t{chrom}\t{start}\t{mapq}\t{cigar}\t{mate_chrom}"
        f"\t{mate}\t{insert}\t{sequence}\t{quality}\tRG:Z:rg\n"
    )


def paired_reads(reference):
    reads = []
    for start in range(0, 1300, 3):
        for flag, offset, mate, insert in (
            (99, start, start + 101, 200),
            (147, start + 100, start + 1, -200),
        ):
            sequence = reference[offset:offset + 100]
            if offset <= 500 < offset + 100:
                sequence = replace_base(sequence, 500 - offset)
            record = sam_record(f"r{start}", flag, offset + 1, "100M", sequence, mate, insert)
            reads.append((offset, record))
    return [record for _, record in sorted(reads)]


def unpaired_reads(reference, case):
    for start in range(0, len(reference) - 120, 3):
        for copy in range(2):
            sequence = reference[start:start + 120]
            cigar = "120M"
            if case in {"bases", "missing-quality", "nanopore", "variant"} or (case == "diploid" and copy == 0):
                if start + 12 < 300 < start + 105:
                    sequence = replace_base(sequence, 300 - start)
                if start + 12 < 620 < start + 105:
                    offset = 620 - start
                    sequence = sequence[:offset] + "AC" + sequence[offset:]
                    cigar = f"{offset}M2I{120 - offset}M"
                if start + 12 < 996 < start + 105:
                    offset = 996 - start
                    sequence = sequence[:offset] + sequence[offset + 3:]
                    cigar = f"{offset}M3D{117 - offset}M"
            quality = "*" if case == "missing-quality" else None
            yield sam_record(f"r{start}_{copy}", 0, start + 1, cigar, sequence, quality=quality)


def novel_reads():
    sequence = "".join(Random(100).choices("ACGT", k=800))
    for start in range(len(sequence) - 120):
        copies = 5 if start < 10 or start > len(sequence) - 130 else 1
        for copy in range(copies):
            yield sam_record(f"u{start}_{copy}", 4, 0, "*", sequence[start:start + 120])


def circular_reads(reference):
    records = []
    for offset in range(1, 50):
        for start in (offset, offset + 1500):
            sequence = reference[start:start + 520]
            record = sam_record(f"end{offset}", 0, start + 1, "520M", sequence)
            records.append((start, record))
    for start in range(0, len(reference) - 280, 5):
        record = sam_record(f"cov{start}", 0, start + 1, "280M", reference[start:start + 280])
        records.append((start, record))
    return [record for _, record in sorted(records)]


def wrapped_reads(genome, reference):
    """Reads around a circle, split where the contig ends."""
    records = []
    length = 1500
    for start in range(0, len(genome), 15):
        sequence = (genome * 2)[start:start + length]
        aligned = min(length, len(reference) - start)
        cigar = f"{aligned}M{length - aligned}S" if aligned < length else f"{length}M"
        records.append((start, sam_record(f"w{start}", 0, start + 1, cigar, sequence)))
        clip = len(genome) - start
        if clip < length:
            records.append((0, sam_record(f"w{start}", 2048, 1, f"{clip}S{length - clip}M", sequence)))
    return [record for _, record in sorted(records)]


def local_reads(reference):
    for start in range(0, len(reference) - 120, 3):
        if start < 650 < start + 120:
            left = 650 - start
            cigar = f"{left}M45D{120 - left}M"
        else:
            cigar = "120M"
        offset = 45 if start >= 650 else 0
        for copy in range(2):
            yield sam_record(f"r{start}_{copy}", 0, start + offset + 1, cigar, reference[start:start + 120])


def make_genome(case):
    length = 6000 if case.startswith("circles-") else 1500
    return "".join(Random(31).choices("ACGT", k=length))


def make_fixture(work, case):
    sequence = make_genome(case)
    reference = sequence
    if case in {"gaps", "novel"}:
        reference = sequence[:690] + "N" * 25 + sequence[715:]
    elif case == "circles":
        reference = sequence[-300:] + sequence + sequence[:300]
    elif case.startswith("circles-"):
        reference = sequence + sequence[:int(case.split("-")[1])]
    elif case == "local":
        extra = "".join(Random(42).choices("ACGT", k=45))
        reference = sequence[:650] + extra + sequence[650:]
    fasta = work / "ref.fa"
    fasta.write_text(f">ctg first contig\n{reference}\n", encoding="ascii")
    sam = work / "reads.sam"
    with sam.open("w", encoding="ascii", newline="\n") as out:
        out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{len(reference)}\n@RG\tID:rg\tSM:sample\n")
        if case in {"paired", "auto"}:
            out.writelines(paired_reads(sequence))
        elif case == "circles":
            out.writelines(circular_reads(reference))
        elif case.startswith("circles-"):
            out.writelines(wrapped_reads(sequence, reference))
        elif case == "local":
            out.writelines(local_reads(sequence))
        else:
            out.writelines(unpaired_reads(sequence, case))
        if case == "novel":
            out.writelines(novel_reads())
    bam = work / "reads.bam"
    subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    return fasta, bam


def run_pilon(command, args, directory):
    directory.mkdir()
    with (directory / "run.log").open("wb") as log:
        process = subprocess.run(command + args, cwd=directory, stdout=log, stderr=subprocess.STDOUT)
    if process.returncode:
        raise RuntimeError((directory / "run.log").read_text())


def compare(upstream, candidate):
    filenames = sorted(path.name for path in upstream.iterdir() if path.name != "run.log")
    rust_filenames = sorted(path.name for path in candidate.iterdir() if path.name != "run.log")
    assert filenames == rust_filenames, (filenames, rust_filenames)
    for name in filenames:
        expected = (upstream / name).read_bytes()
        actual = (candidate / name).read_bytes()
        if expected != actual:
            difference = difflib.unified_diff(
                expected.decode().splitlines(), actual.decode().splitlines(), name, f"rust/{name}"
            )
            raise AssertionError("\n".join(list(difference)[:32]))


CASES = ["bases", "paired", "auto", "diploid", "gaps", "local", "novel",
         "nanopore", "missing-quality", "targets", "variant", "circles", "circles-0", "circles-51", "circles-282"]


def run_case(java, rust, directory, case):
    work = Path(directory) / case
    work.mkdir()
    fasta, bam = make_fixture(work, case)
    mode = {"auto": "all", "gaps": "all", "local": "local", "novel": "all,novel",
            "circles": "all,circles", "variant": "all"}.get(case, "circles" if "circles" in case else "bases")
    read_type = {"paired": "--frags", "auto": "--bam", "nanopore": "--nanopore"}.get(case, "--unpaired")
    args = ["--genome", fasta, read_type, bam, "--changes", "--vcf", "--tracks", "--fix", mode,
            "--minmq", "60", "--minqual", "3", "--mindepth", "0.25"]
    if case == "diploid":
        args += ["--diploid", "--iupac", "--vcfqe"]
    if case == "gaps":
        args += ["--dumpreads"]
    if case == "targets":
        args += ["--targets", "ctg:110-1350"]
    if case == "variant":
        args += ["--variant"]
    run_pilon(java, args, work / "java")
    run_pilon(rust, args, work / "rust")
    if case == "local":
        assert "BreakFix" in (work / "java" / "run.log").read_text()
    if case.startswith("circles"):
        expected_log = (work / "java" / "run.log").read_text()
        actual_log = (work / "rust" / "run.log").read_text()
        assert "Candidate circles:" in expected_log and "Candidate circles:" in actual_log
        assert "ClosedCircle" in expected_log and "ClosedCircle" in actual_log
        genome = make_genome(case)
        closed = "".join((work / "rust" / "pilon.fasta").read_text().splitlines()[1:])
        assert len(closed) == len(genome) and closed in genome * 2, len(closed)
    compare(work / "java", work / "rust")
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("rust", type=Path)
    parser.add_argument("--jobs", type=int, default=4, help="cases to run at once (each JVM may use 1 GB)")
    options = parser.parse_args()
    # Pilon formats VCF numbers with the JVM default locale; pin it so the decimal separator is a dot.
    java = ["java", "-Duser.language=en", "-Duser.country=US", "-Xmx1g", "-jar", options.jar.resolve()]
    rust = [options.rust.resolve()]
    assert subprocess.check_output(java + ["--version"]) == subprocess.check_output(rust + ["--version"])
    failed = []
    with TemporaryDirectory(prefix="pilon-conformance-") as directory:
        with ThreadPoolExecutor(max_workers=options.jobs) as pool:
            futures = {case: pool.submit(run_case, java, rust, directory, case) for case in CASES}
            for case, future in futures.items():
                error = future.exception()
                if error is None:
                    print(f"{case}: output files match", flush=True)
                else:
                    failed.append(case)
                    print(f"{case}: FAILED {type(error).__name__}\n{error}", flush=True)
    if failed:
        raise SystemExit(f"failed cases: {', '.join(failed)}")


if __name__ == "__main__":
    main()
