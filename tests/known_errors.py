#!/usr/bin/env python3
"""Add known errors to a finished genome, and count those that polishing corrected.

    known_errors.py add finished.fa draft.fa errors.json
    known_errors.py count finished.fa errors.json polished.fa...

The genome must have a single sequence.
"""

import json
import sys
from random import Random

FLANK = 20


def read_fasta(path):
    with open(path) as file:
        return "".join(line.strip() for line in file if not line.startswith(">")).upper()


def add(finished, draft_path, errors_path):
    rng = Random(1)
    sites = sorted(rng.sample(range(1000, len(finished) - 1000), 1000))
    kinds = ["substitution"] * 500 + ["missing"] * 225 + ["extra"] * 225 + ["gap"] * 50
    rng.shuffle(kinds)
    draft, errors, start = [], [], 0
    for at, kind in zip(sites, kinds):
        if at < start + 500:
            continue
        draft.append(finished[start:at])
        size = rng.choice([1, 1, 1, 2, 3, 5])
        if kind == "substitution":
            size = 1
            draft.append(rng.choice([base for base in "ACGT" if base != finished[at]]))
        elif kind == "extra":
            draft.append("".join(rng.choice("ACGT") for _ in range(size)))
            size = 0
        elif kind == "gap":
            size = rng.choice([50, 100, 200, 400])
            draft.append("N" * size)
        start = at + size
        errors.append((at, kind, size))
    draft = "".join(draft) + finished[start:]
    with open(draft_path, "w") as file:
        file.write(">chr\n")
        file.writelines(draft[i:i + 80] + "\n" for i in range(0, len(draft), 80))
    with open(errors_path, "w") as file:
        json.dump(errors, file)


def count(finished, errors_path, paths):
    with open(errors_path) as file:
        errors = json.load(file)
    for path in paths:
        polished, right, total = read_fasta(path), {}, {}
        for at, kind, size in errors:
            total[kind] = total.get(kind, 0) + 1
            around = finished[at - FLANK:at + size + FLANK]
            right[kind] = right.get(kind, 0) + (around in polished)
        print(path, *(f"{kind} {right[kind]}/{total[kind]}" for kind in sorted(total)))


if __name__ == "__main__":
    command, genome, *rest = sys.argv[1:]
    if command == "add":
        add(read_fasta(genome), *rest)
    else:
        count(read_fasta(genome), rest[0], rest[1:])
