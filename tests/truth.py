#!/usr/bin/env python3
"""Polish drafts made from known genomes and compare the result with the genome.

This finds errors that the port shares with Pilon, which upstream_fuzz.py cannot see.
Each draft has gaps, indels and substitutions, often close together, and the reads
are free of errors, apart from indels in long reads, so polishing should give back the genome exactly. The change
report and the VCF must also lead from the draft to the polished sequence.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
from pathlib import Path
from random import Random
import shutil
import subprocess
from tempfile import mkdtemp

from upstream_fuzz import align, random_bases

READ, INSERT = 101, 300


KINDS = (
    "small", "gaps", "pairs", "breaks", "tandem", "repeats", "alleles", "ends", "wide",
    "sparse", "clusters", "copies", "hybrid", "nanopore",
)
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}


def make_draft(rng, truth, clusters):
    edits, at = [], 600
    while at < len(truth) - 700:
        size = rng.choice([60, 120, 150])
        if clusters == "gaps":
            edits.append((at, size, "N" * size))
            around = [at - rng.randint(1, 320), at + size + rng.randint(0, 320)]
        elif clusters == "pairs":
            # Bases missing or doubled between two gaps that are filled one by one.
            space = rng.randint(100, 500)
            edits += [(at, 60, "N" * 60), (at + 60 + space, 60, "N" * 60)]
            place, length = at + 60 + rng.randint(20, space - 45), rng.choice([1, 5, 25])
            double = truth[place:place + length]
            edits.append(rng.choice([(place, length, ""), (place, 0, double)]))
            around = []
        elif clusters == "breaks":
            edits.append((at, size, ""))
            around = [at + size + rng.choice([0, 0, 1, rng.randint(2, 320)])]
        else:
            around = [at]
        for place in around:
            if rng.random() < 0.7:
                other = OTHER[truth[place]]
                edits.append((place, *rng.choice([(1, ""), (0, rng.choice("ACGT")), (1, other)])))
            elif clusters == "small" and rng.random() < 0.5:
                # A missing base before a wrong one.
                absent = {truth[place - 1], truth[place], truth[place + 1], truth[place + 2]}
                wrong = sorted(set("ACGT") - absent)
                if wrong and truth[place] != truth[place - 1]:
                    edits += [(place, 1, ""), (place + 1, 1, wrong[0])]
        at += rng.randint(1000, 1500)
    return place_edits(truth, edits)


def place_edits(truth, edits):
    """Return a draft and its (truth, draft, length) aligned blocks."""
    draft, blocks, t, d = [], [], 0, 0
    for place, removed, added in sorted(edits):
        if place < t:
            continue
        draft += [truth[t:place], added]
        blocks.append((t, d, place - t))
        d += place - t
        if len(added) == removed == 1:
            blocks.append((place, d, 1))
        t, d = place + removed, d + len(added)
    blocks.append((t, d, len(truth) - t))
    return "".join(draft) + truth[t:], [block for block in blocks if block[2]]


def make_tandem(rng):
    """Gaps beside a tandem repeat, which keeps them open, with an indel at the gap."""
    truth, edits = random_bases(rng, 1500), []
    for _ in range(4):
        gap, size = len(truth), rng.choice([60, 100])
        near = rng.choice([gap - rng.randint(1, 45), gap + size + rng.randint(1, 45)])
        edits += [(gap, size, "N" * size), (near, 1, "")]
        repeat = random_bases(rng, rng.randint(2, 6)) * rng.randint(40, 80)
        truth += random_bases(rng, size + rng.randint(150, 600)) + repeat
        truth += random_bases(rng, 1500)
    return truth, *place_edits(truth, edits)


def make_ends(rng):
    """Gaps between contigs whose ends overlap, some with a tandem repeat nearby."""
    truth, edits = random_bases(rng, 1500), []
    for _ in range(4):
        overlap = rng.randint(30, 300)
        copy = truth[-overlap:]
        if rng.random() < 0.5:
            place = rng.randrange(overlap)
            copy = copy[:place] + rng.choice(["", copy[place] * 2]) + copy[place + 1:]
        edits.append((len(truth), 0, "N" * 100 + copy))
        truth += random_bases(rng, rng.randint(200, 300))
        truth += random_bases(rng, 30) * rng.choice([1, 3]) + random_bases(rng, 1500)
    return truth, *place_edits(truth, edits)


def make_wide(rng):
    """Gaps that are often too wide to close with the reads at hand."""
    truth, edits = random_bases(rng, 1200), []
    for _ in range(8):
        size = rng.randint(50, 500)
        edits.append((len(truth), size, "N" * size))
        truth += random_bases(rng, size + 1200)
    return truth, *place_edits(truth, edits)


def make_sparse(rng):
    """Gaps with an error beside them, some between contigs that abut."""
    truth, edits = random_bases(rng, 1200), []
    for _ in range(8):
        gap, size = len(truth), rng.choice([0, 20, 60])
        edits.append((gap, size, "N" * (size or 100)))
        near = rng.choice([gap - rng.randint(5, 40), gap + size + rng.randint(1, 40)])
        edits.append((near, *rng.choice([(1, ""), (0, OTHER[truth[-1]])])))
        truth += random_bases(rng, size + 1200)
        if near < gap:
            edits.append((gap + size, 0, OTHER[truth[gap + size]]))
    return truth, *place_edits(truth, edits)


def make_clusters(rng):
    """Several gaps close together, some of the wrong size, with few bases between them."""
    truth, edits = random_bases(rng, 1500), []
    for _ in range(4):
        for _ in range(rng.randint(2, 4)):
            size = rng.choice([12, 60, 200, 600])
            edits.append((len(truth), size, "N" * rng.choice([size, size, 10, 100])))
            space = rng.choice([rng.randint(12, 100), rng.randint(101, 170), rng.randint(171, 450)])
            count = rng.choice([0, 0, 1, 1, 2, 3])
            for place in sorted(rng.sample(range(2, space - 2, 3), min(count, space // 12))):
                at = len(truth) + size + place
                edits.append((at, 1, rng.choice(["", "?"])))
            truth += random_bases(rng, size + space)
        truth += random_bases(rng, 1500)
    # Another base than the right one.
    edits = [
        (at, size, rng.choice("ACGT".replace(truth[at], "")) if added == "?" else added)
        for at, size, added in edits
    ]
    return truth, *place_edits(truth, edits)


def make_copies(rng):
    """Gaps with two copies of a repeat on the same side, one of them at the gap."""
    truth, edits = random_bases(rng, 1500), []
    for _ in range(4):
        repeat = random_bases(rng, rng.choice([60, 80, 120, 200]))
        flank = repeat + random_bases(rng, rng.choice([20, 60, 120, 200])) + repeat
        size = rng.choice([20, 60, 100, 200])
        if rng.random() < 0.5:
            edits.append((len(truth) + len(flank), size, "N" * size))
            truth += flank
        else:
            edits.append((len(truth), size, "N" * size))
            truth += random_bases(rng, size) + flank
        truth += random_bases(rng, size + 1500)
    return truth, *place_edits(truth, edits)


def make_hybrid(rng):
    """Runs of one base with a base missing from the draft, or doubled in it."""
    truth, edits = random_bases(rng, 300), []
    for _ in range(12):
        base = rng.choice([other for other in "ACGT" if other != truth[-1]])
        edits.append(rng.choice([(len(truth), 1, ""), (len(truth), 0, base)]))
        truth += base * rng.randint(5, 9) + OTHER[base] + random_bases(rng, 500)
    return truth, *place_edits(truth, edits)


def make_alleles(rng):
    """Gaps with a deletion beside them that only half of the reads have."""
    truth, gaps, sites = random_bases(rng, 9000), [], []
    for at in range(1200, 7800, 1500):
        gaps.append((at, 60, "N" * 60))
        sites.append(rng.choice([at - rng.randint(4, 100), at + 60 + rng.randint(1, 100)]))
    draft, blocks = place_edits(truth, gaps)
    other, other_blocks, start, removed = "", [], 0, 0
    for site in sites + [len(truth)]:
        for t, d, length in blocks:
            low, high = max(t, start), min(t + length, site)
            if low < high:
                other_blocks.append((low - removed, d + low - t, high - low))
        other += truth[start:site]
        start, removed = site + 3, removed + 3
    return truth, draft, blocks, (other, other_blocks), sites


def make_repeats(rng):
    """A genome, and a draft with gaps that lie between two copies of a repeat."""
    truth, edits = random_bases(rng, 1500), []
    for _ in range(4):
        repeat = random_bases(rng, rng.choice([100, 120, 200, 350]))
        truth += repeat + random_bases(rng, rng.randint(0, 200))
        size = rng.choice([100, 300, 600])
        edits.append((len(truth), size, "N" * size))
        truth += random_bases(rng, size + rng.randint(0, 200)) + repeat
        truth += random_bases(rng, 1500)
    return truth, *place_edits(truth, edits)


def clip(placed):
    """Clip a read that crosses a gap, as aligners do, to its longer side."""
    if not placed:
        return placed
    position, ops = placed
    ops = [tuple(op) for op in ops]
    for at in range(len(ops) - 1):
        if {ops[at][1], ops[at + 1][1]} == {"I", "D"}:
            before, after = ops[:at], ops[at + 2:]
            covered = [sum(n for n, op in part if op == "M") for part in (before, after)]
            total = sum(n for n, op in ops if op != "D")
            if covered[0] >= covered[1]:
                kept = sum(n for n, op in before if op != "D")
                return clip((position, before + [(total - kept, "S")]))
            kept = sum(n for n, op in after if op != "D")
            position += sum(n for n, op in ops[:at + 2] if op in "MD")
            return clip((position, [(total - kept, "S")] + after))
    return position, ops


def make_reads(rng, truth, blocks, depth, size=INSERT, jumps=False, name="r"):
    """Pairs that face each other, or away from each other if they are jumps."""
    for serial in range(depth * len(truth) // (2 * READ)):
        insert = max(READ, int(rng.gauss(size, size / 15)))
        start = rng.randint(0, len(truth) - insert)
        mates = []
        for low in (start, start + insert - READ):
            sequence = truth[low:low + READ]
            placed = clip(align(blocks, low, low + READ))
            if placed and max(length for length, op in placed[1] if op == "M") < 20:
                placed = None
            mates.append((sequence, placed))
        for index, (sequence, placed) in enumerate(mates):
            mate = mates[1 - index][1]
            reverse = index != jumps
            flag = 1 | (64, 128)[index]
            flag |= (16 if reverse else 0) if placed else 4
            flag |= (0 if reverse else 32) if mate else 8
            fields = ["*", 0, 0, "*", "*", 0, 0]
            if placed or mate:
                position = (placed or mate)[0] + 1
                fields = ["ctg", position, 0, "*", "=", (mate or placed)[0] + 1, 0]
            if placed:
                fields[2:4] = [60, "".join(f"{length}{op}" for length, op in placed[1])]
            if placed and mate:
                flag |= 2
                ends = [p + sum(n for n, op in ops if op in "MD") for p, ops in (placed, mate)]
                span = max(ends) - min(placed[0], mate[0])
                fields[6] = -span if index else span
            yield "\t".join(map(str, [f"{name}{serial}", flag, *fields, sequence, "I" * READ]))


def make_long(rng, truth, blocks, depth, size=1000, name="l"):
    """Single reads with an indel of one base about every hundred bases."""
    for serial in range(depth * len(truth) // size):
        start = rng.randint(0, len(truth) - size)
        bases = truth[start:start + size]
        position, ops = clip(align(blocks, start, start + size))
        parts, sequence, offset = [], "", 0
        for length, op in ops:
            while op == "M" and length > 120:
                step = rng.randint(30, 90)
                sequence += bases[offset:offset + step]
                parts += [(step, "M"), (1, kind := rng.choice("ID"))]
                if kind == "I":
                    sequence += rng.choice("ACGT")
                else:
                    step += 1
                offset, length = offset + step, length - step
            parts.append((length, op))
            if op in "MIS":
                sequence += bases[offset:offset + length]
                offset += length
        cigar = "".join(f"{length}{op}" for length, op in parts)
        fields = [f"{name}{serial}", 0, "ctg", position + 1, 60, cigar, "*", 0, 0]
        yield "\t".join(map(str, [*fields, sequence, "I" * len(sequence)]))


def apply(draft, events):
    pieces, done = [], 0
    for place, before, after in events:
        assert place >= done, f"overlapping change at {place + 1}"
        assert draft[place:place + len(before)] == before, f"wrong reference at {place + 1}"
        pieces += [draft[done:place], after]
        done = place + len(before)
    return "".join(pieces) + draft[done:]


def change_events(path):
    for line in path.read_text().splitlines():
        old, _, before, after = line.split()
        yield int(old.rsplit(":", 1)[1].split("-")[0]) - 1, before.strip("."), after.strip(".")


def vcf_events(path):
    events = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        _, place, _, before, after, _, status, info, _, genotype = line.split("\t")
        if genotype != "1/1" or status != "PASS" or after == ".":
            continue
        place = int(place) - 1
        if len(before) != len(after) or "SVTYPE" in info:
            if before[0] == after[0]:
                place, before, after = place + 1, before[1:], after[1:]
            else:
                before, after = before[:-1], after[:-1]
        events.append((place, before, after))
    # An insertion comes before a change of the base at the same place.
    return sorted(events, key=lambda event: (event[0], len(event[1])))


def is_partial(result, truth, overlap=0):
    """Whether the result is right apart from the gaps it still has. Some bases may
    be on both sides of a gap."""
    at = 0
    for piece in filter(None, result.split("N")):
        at = truth.find(piece, max(0, at - overlap))
        if at < 0:
            return False
        at += len(piece)
    return True


def covered(draft, text, size):
    """Which bases of the draft lie in pieces of a given size that the text has."""
    known = {text[i:i + size] for i in range(len(text) - size + 1)}
    found = [False] * len(draft)
    for i in range(len(draft) - size + 1):
        if draft[i:i + size] in known:
            found[i:i + size] = [True] * size
    return found


def count_lost(draft, truth, result):
    """Bases of the draft that are right, but missing from the result."""
    # Ns can move, which cuts pieces that are kept.
    right, kept = covered(draft, truth, 25), covered(draft, result, 12)
    return sum(a and not b for a, b in zip(right, kept))


def run_seed(pilon, root, seed, clusters):
    work = root / f"{clusters}-{seed}"
    work.mkdir()
    rng = Random(f"{clusters}-{seed}")
    other = None
    if clusters == "alleles":
        truth, draft, blocks, other, sites = make_alleles(rng)
    elif clusters == "repeats":
        truth, draft, blocks = make_repeats(rng)
    elif clusters == "ends":
        truth, draft, blocks = make_ends(rng)
    elif clusters == "wide":
        truth, draft, blocks = make_wide(rng)
    elif clusters == "clusters":
        truth, draft, blocks = make_clusters(rng)
    elif clusters == "copies":
        truth, draft, blocks = make_copies(rng)
    elif clusters == "sparse":
        truth, draft, blocks = make_sparse(rng)
    elif clusters == "hybrid":
        truth, draft, blocks = make_hybrid(rng)
    elif clusters == "nanopore":
        truth = random_bases(rng, 12000)
        draft, blocks = place_edits(truth, [])
    elif clusters == "tandem":
        truth, draft, blocks = make_tandem(rng)
    else:
        truth = random_bases(rng, 12000)
        draft, blocks = make_draft(rng, truth, clusters)
    (work / "ref.fa").write_text(f">ctg\n{draft}\n")
    header = f"@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:{len(draft)}\n"
    depth = {"wide": 25, "sparse": 16, "clusters": 30, "hybrid": 40}.get(clusters, 60)
    libraries = {"frags": make_reads(rng, truth, blocks, depth)}
    if clusters == "nanopore":
        libraries = {"nanopore": make_long(rng, truth, blocks, 40)}
    if clusters == "hybrid":
        libraries[rng.choice(["nanopore", "pacbio"])] = chain(
            make_long(rng, truth, blocks, 30),
            # Long reads can miscount a run as the draft does.
            make_long(rng, draft, [(0, 0, len(draft))], 30, name="d"),
        )
    if other:
        libraries["frags"] = chain(libraries["frags"], make_reads(rng, *other, 60, name="b"))
    if clusters == "repeats":
        # Only long inserts reach the middle of a wide gap.
        libraries["jumps"] = make_reads(rng, truth, blocks, 60, 2000, True)
    command = pilon + ["--genome", "ref.fa", "--changes", "--vcf"]
    quiet = {"check": True, "capture_output": True, "cwd": work}
    for name, reads in libraries.items():
        (work / f"{name}.sam").write_text(header + "\n".join(reads) + "\n")
        subprocess.run(["samtools", "sort", "-o", f"{name}.bam", f"{name}.sam"], **quiet)
        subprocess.run(["samtools", "index", f"{name}.bam"], **quiet)
        command += [f"--{name}", f"{name}.bam"]
    with (work / "run.log").open("wb") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, cwd=work, check=True)
    result = "".join((work / "pilon.fasta").read_text().splitlines()[1:])
    # Pilon may leave a break as it is, but then it has to say so.
    unsolved = "NoSolution" in (work / "run.log").read_text()
    problems = []
    if clusters in ("tandem", "repeats", "alleles", "ends", "wide"):
        restored = result
        if other:
            # Either allele is right.
            for site in sites:
                before, after = truth[site - 12:site], truth[site + 3:site + 15]
                restored = restored.replace(before + after, truth[site - 12:site + 15])
                for n in range(1, 12):
                    # The site can be close to a gap that is left.
                    left, right = "N" + before[-n:], after[:n] + "N"
                    lost = truth[site:site + 3]
                    restored = restored.replace(left + after, left + lost + after)
                    restored = restored.replace(before + right, before + lost + right)
        if clusters == "ends":
            # An open gap keeps both ends, one of which can have an error.
            growth = len(result.replace("N", "")) - len(draft.replace("N", ""))
            if growth > 10:
                problems.append(f"{growth} bases are repeated beside gaps")
        # Paths that meet with fewer than 12 shared bases are not recognized.
        elif not is_partial(restored, truth, 11 if clusters == "wide" else 0):
            problems.append("the sequence beside a gap is wrong")
    elif clusters in ("sparse", "clusters"):
        # Errors that few reads cover may stay, but nothing may be on both sides of a gap.
        pieces = [piece for piece in result.split("N") if piece]
        for left, right in zip(pieces, pieces[1:]):
            shared = next((n for n in range(300, 11, -1) if left[-n:] == right[:n]), 0)
            if shared:
                problems.append(f"{shared} bases are repeated beside a gap")
    # A repeat can be ambiguous, but correct bases may not be lost.
    elif clusters != "copies" and result != truth and not unsolved:
        problems.append(f"sequence differs (length {len(result)}, expected {len(truth)})")
    lost = count_lost(draft, truth, result)
    # Pilon can replace the bases between close gaps with Ns. See DECISIONS.md.
    if lost > 11 and clusters != "clusters":
        problems.append(f"{lost} correct bases of the draft are lost")
    for name, events in (("pilon.changes", change_events), ("pilon.vcf", vcf_events)):
        try:
            if apply(draft, events(work / name)) != result:
                problems.append(f"{name} does not give the polished sequence")
        except AssertionError as error:
            problems.append(f"{name}: {error}")
    if not problems:
        shutil.rmtree(work)
    return problems, unsolved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilon", type=Path, help="Pilon executable, or a JAR")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cases", type=int, default=40, help="cases of each kind")
    parser.add_argument("--first-seed", type=int, default=0)
    parser.add_argument("--kinds", nargs="+", choices=KINDS, default=KINDS)
    options = parser.parse_args()
    pilon = [options.pilon.resolve()]
    if options.pilon.suffix == ".jar":
        pilon = ["java", "-Duser.language=en", "-Duser.country=US", "-Xmx1g", "-jar"] + pilon
    root = Path(mkdtemp(prefix="pilon-truth-"))
    failed = open_breaks = 0
    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        for kind in options.kinds:
            seeds = range(options.first_seed, options.first_seed + options.cases)
            results = pool.map(lambda seed: run_seed(pilon, root, seed, kind), seeds)
            for seed, (problems, unsolved) in zip(seeds, results):
                open_breaks += unsolved
                failed += bool(problems)
                if problems:
                    print(f"{kind} {seed}: {'; '.join(problems)}", flush=True)
    print(f"{len(options.kinds) * options.cases} cases, {failed} failed, {open_breaks} with a break reported as unsolved")
    if failed:
        print(f"The failed cases are in {root}")
    else:
        root.rmdir()
    raise SystemExit(bool(failed))


if __name__ == "__main__":
    main()
