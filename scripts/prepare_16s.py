"""Extract 46 oriented 16S loci from the archived coordinate list and assembly FASTAs."""
import argparse
import csv
import re
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def fasta_records(path):
    header = None
    sequence = []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence).upper()
                header, sequence = line[1:].strip(), []
            elif line.strip():
                sequence.append(line.strip())
    if header is not None:
        yield header, "".join(sequence).upper()


def extract(row, genome_dir, rna_dir):
    genome, contig = row["genome"], row["contig"]
    start, end = int(row["start0"]), int(row["end0"])
    file = genome_dir / (genome + ".fna")
    if not file.is_file():
        raise ValueError(f"Missing genome: {file}")
    # Some archives retain the original contig ID as a separate token in the description.
    pattern = re.compile(r"(?<![A-Za-z0-9_.])" + re.escape(contig) + r"(?![A-Za-z0-9_.])")
    matches = [seq for name, seq in fasta_records(file) if pattern.search(name)]
    if len(matches) == 1:
        if not 0 <= start < end <= len(matches[0]):
            raise ValueError(f"{genome}: coordinates outside contig {contig}")
        sequence = matches[0][start:end]
        if row["strand"] == "-":
            sequence = sequence.translate(COMPLEMENT)[::-1]
        source = "archived_coordinates"
    elif not matches and genome.startswith("SRR") and rna_dir is not None:
        # Deposited submissions may rename local scaffolds. Never assign one study MAG to another.
        candidate = rna_dir / genome / "longest_16s.notes.fasta"
        if not candidate.is_file():
            raise ValueError(f"{genome}: original contig name missing; also missing {candidate}")
        predicted = list(fasta_records(candidate))
        if len(predicted) != 1 or not predicted[0][0].startswith(genome + "_"):
            raise ValueError(f"{genome}: check study MAG name and unique Barrnap candidate")
        sequence = predicted[0][1]
        source = "new_barrnap_candidate_matching_length"
    else:
        raise ValueError(f"{genome}: expected one match for contig {contig}, found {len(matches)}")
    if len(sequence) != int(row["length"]) or not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", sequence):
        raise ValueError(f"{genome}: length or sequence does not match the archived locus")
    return sequence, source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genomes", type=Path, help="Directory with named, uncompressed genome .fna files")
    parser.add_argument("output", type=Path, help="New result directory")
    parser.add_argument("--rna-dir", type=Path, help="Optional per-study-MAG predictions from scripts/rna.sh")
    args = parser.parse_args()
    metadata = Path(__file__).resolve().parents[1] / "metadata" / "loci_16s.tsv"
    with metadata.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 46 or len({r["genome"] for r in rows}) != 46 or len({r["sequence_id"] for r in rows}) != 46:
        parser.error("Expected 46 uniquely identified genomes and sequences")
    records = []
    try:
        for row in rows:
            sequence, source = extract(row, args.genomes, args.rna_dir)
            records.append((row, sequence, source))
    except ValueError as exc:
        parser.exit(1, str(exc) + "\n")
    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output / "all_16S_seqs.fasta").open("w") as fasta, (args.output / "source_map.tsv").open("w") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow([*rows[0], "extraction"])
        for row, sequence, source in records:
            fasta.write(">" + row["sequence_id"] + "\n" + sequence + "\n")
            writer.writerow([*row.values(), source])
    print(f"Prepared {len(records)} sequences. See source_map.tsv before submitting to MAFFT.")


if __name__ == "__main__":
    main()
