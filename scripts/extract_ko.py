#!/usr/bin/env python3
"""Extract gene–KO pairs or the revised type-genome evidence columns from eggNOG-mapper v2."""
import argparse
from pathlib import Path
import re
import sys


SUMMARY = ("query", "eggNOG_OGs", "COG_category", "Preferred_name", "Description", "GOs",
           "EC", "KEGG_ko", "KEGG_Pathway", "KEGG_Module", "KEGG_Reaction", "PFAMs")


def extract(source, output, output_format):
    summary = output_format == "gene-summary"
    required = SUMMARY if summary else ("query", "KEGG_ko")
    columns = None
    output.write("\t".join(("Gene_ID", *SUMMARY[1:])) + "\n" if summary else "gene_id\tKEGG_KO\n")
    for line_number, line in enumerate(source, start=1):
        fields = line.rstrip("\r\n").split("\t")
        first = fields[0]
        if first == "#query" or first == "query":
            fields[0] = "query"
            missing = [name for name in required if name not in fields]
            if missing:
                raise ValueError(f"Line {line_number}: missing eggNOG columns: {', '.join(missing)}")
            columns = [fields.index(name) for name in required]
            continue
        if first.startswith("#") or not line.strip():
            continue
        if columns is None or len(fields) <= max(columns):
            raise ValueError(f"Line {line_number}: missing header or truncated eggNOG row.")
        gene = fields[columns[0]].strip()
        if not gene:
            raise ValueError(f"Line {line_number}: missing query ID.")
        if summary:
            output.write("\t".join(fields[i] for i in columns) + "\n")
            continue
        assignments = fields[columns[1]]
        seen = set()
        for value in assignments.split(","):
            ko = value.strip()
            if ko in {"", "-"}:
                continue
            if ko.startswith("ko:"):
                ko = ko[3:]
            if not re.fullmatch(r"K[0-9]{5}", ko):
                raise ValueError(f"Line {line_number}: invalid KEGG KO {ko!r}.")
            if ko not in seen:
                output.write(f"{gene}\t{ko}\n")
                seen.add(ko)
    if columns is None:
        raise ValueError("Missing eggNOG-mapper #query header.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--format", choices=("gene-ko", "gene-summary"), default="gene-ko",
                        help="gene-ko expands distinct KOs per query; gene-summary retains all annotation rows.")
    parser.add_argument("annotations", type=Path, help="eggNOG-mapper v2 .emapper.annotations")
    parser.add_argument("output", type=Path, help="New TSV file.")
    args = parser.parse_args()
    with args.annotations.open(encoding="utf-8") as source:
        with args.output.open("x", encoding="utf-8") as output:
            try:
                extract(source, output, args.format)
            except (ValueError, OSError):
                args.output.unlink()
                raise


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
