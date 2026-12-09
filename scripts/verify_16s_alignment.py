"""Recover numbered IQ-TREE tip IDs from the historical interleaved MAFFT alignment."""
import argparse
import csv
import hashlib
import re
from pathlib import Path


def fasta_sequences(file):
    result = {}
    name = None
    for line in file.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in result:
                raise ValueError(f"Duplicate FASTA header: {name}")
            result[name] = ""
        elif line.strip():
            if name is None:
                raise ValueError("Missing FASTA header")
            result[name] += line.strip().upper()
    return result


def alignment_blocks(file):
    lines = file.read_text().splitlines()
    if not lines or not lines[0].startswith("CLUSTAL"):
        raise ValueError("Expected MAFFT CLUSTAL alignment")
    block = []
    for line in lines[1:] + [""]:
        if not line.strip():
            if block:
                yield block
                block = []
        elif line[0].isspace() and set(line.strip()) <= set(".*: "):
            continue
        else:
            match = re.fullmatch(r"(\S+)\s+([A-Za-z.-]+)(?:\s+\d+)?\s*", line)
            if not match:
                raise ValueError(f"Unexpected alignment line: {line[:30]}")
            block.append(match.groups())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("alignment", type=Path)
    p.add_argument("unaligned_fasta", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    original = fasta_sequences(args.unaligned_fasta)
    blocks = list(alignment_blocks(args.alignment))
    if not blocks or len(original) != 46:
        raise ValueError("Expected the archived alignment and 46 source sequences")
    names = [name for name, _ in blocks[0]]
    if len(names) != len(original) or any([n for n, _ in b] != names for b in blocks):
        raise ValueError("Interleaved rows are missing or out of order")
    rows = []
    widths = set()
    seen = set()
    for idx, short in enumerate(names):
        aligned = "".join(b[idx][1] for b in blocks).upper()
        widths.add(len(aligned))
        seq = aligned.replace("-", "").replace(".", "")
        hits = [id_ for id_, dna in original.items() if id_.startswith(short) and dna == seq]
        if len(hits) != 1 or hits[0] in seen:
            raise ValueError(f"Row {idx+1}: missing or ambiguous sequence match")
        full = hits[0]
        seen.add(full)
        m = re.match(r"^(GC[AF]_\d+\.\d+|SRR\d+_bin\.\d+)", full)
        if not m:
            raise ValueError(f"Unrecognized source: {full}")
        rows.append((f"{short}_{idx+1}", m[0], full, len(seq), len(aligned), hashlib.sha256(seq.encode()).hexdigest()))
    if len(widths) != 1:
        raise ValueError("Aligned widths differ")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["tree_tip", "accession", "full_id", "ungapped_bp", "aligned_width", "ungapped_sha256"])
        writer.writerows(rows)
    print(f"{len(rows)} verified mappings. Archived untrimmed width: {widths.pop()}")
    for row in rows[-3:]:
        print(*row[:2], row[3], sep="\t")


if __name__ == "__main__":
    main()
