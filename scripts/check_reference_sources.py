"""Reconcile versioned accessions in the historical reference lists."""
import argparse
import csv
from pathlib import Path


def by_accession(path):
    with path.open(encoding="utf-8", newline="") as source:
        records = list(csv.DictReader(source, delimiter="\t"))
    data = {record["accession"]: record for record in records}
    if len(data) != len(records) or not data:
        raise ValueError(f"{path.name}: empty list or duplicate accession")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_folder", type=Path)
    parser.add_argument("output", type=Path, help="New TSV for the reconciled 181 references")
    args = parser.parse_args()
    source = args.source_folder
    gtdb = by_accession(source / "GTDB_R226_files.tsv")
    downloads = by_accession(source / "NCBI_downloads_21.tsv")
    retrieved = by_accession(source / "NCBI_found_files.tsv")
    search = by_accession(source / "GTDB_search_314.tsv")
    if downloads.keys() != retrieved.keys() or gtdb.keys() & retrieved.keys():
        raise ValueError("The NCBI records or the two input sets disagree.")
    representatives = {a for a, r in search.items() if r["species_representative"] == "true"}
    saved_representatives = {a for a, r in search.items() if r["in_saved_180_export"] == "true"}
    if representatives != saved_representatives:
        raise ValueError("The exported representative set differs from the checked search.")
    meta = Path(__file__).resolve().parents[1] / "metadata"
    expected = (meta / "references_181.txt").read_text().splitlines()
    if len(set(expected)) != len(expected) or set(expected) != gtdb.keys() | retrieved.keys():
        raise ValueError("The union does not match the final reference manifest.")
    outgroup = "GCF_039536745.1"
    ingroup = set(expected) - {outgroup}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "sequence_source", "archived_filename", "role"])
        for acc in expected:
            origin = "GTDB_R226_cluster" if acc in gtdb else "NCBI_FTP"
            writer.writerow([acc, origin, (gtdb.get(acc) or retrieved[acc])["filename"],
                             "outgroup" if acc == outgroup else "reference"])
    print(f"GTDB search: {len(search)}; selected representatives: {len(representatives)}")
    print(f"GTDB R226 local: {len(gtdb)}; NCBI FTP: {len(downloads)}; union: {len(expected)}")
    print(f"Early representatives only: {len(representatives - ingroup)}; final ingroup only: {len(ingroup - representatives)}")
    print(f"Full analysis: {len(expected)} references + 5 study MAGs = {len(expected) + 5}")


if __name__ == "__main__":
    main()
