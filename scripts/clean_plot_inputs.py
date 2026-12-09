"""Clean the study tree labels and archived or newly computed ANI/AAI tables."""
import argparse
import re
from pathlib import Path

import pandas as pd


ACCESSION = re.compile(r'^(GC[AF]_[0-9]+\.[0-9]+|SRR[0-9]+_bin\.[0-9]+)(?:[_.]|$)')
# This archived Newick uses unquoted tip labels with a length after the colon.
LEAF = re.compile(r'(?<=[(,])([^(),:\s]+)(?=:)')

def genome_id(value):
    name = Path(str(value).strip()).name
    match = ACCESSION.match(name)
    if not match:
        raise ValueError(f'Unrecognized genome filename: {name}')
    return match.group(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw', type=Path, help='Tutorial 原始代码 directory')
    parser.add_argument('output', type=Path, help='A new output directory')
    parser.add_argument('--pair-files', nargs=2, type=Path, metavar=('FASTANI_TSV', 'EZAAI_TSV'),
                        help='Use new all-vs-all results from the same 186 genomes. Defaults to archive replay.')
    args = parser.parse_args()
    source = args.raw / '表格清洗'
    archive = args.raw / 'tree' / '16s' / 'mini-heatmap'
    out = args.output
    metadata = pd.read_csv(source / 'xly2_filter.csv', keep_default_na=False)
    metadata['accession'] = metadata['accession'].map(genome_id)
    labels = metadata['s'].str.replace(r'\s+', '', regex=True).str.removeprefix('s__')
    metadata['s'] = labels.mask(labels.eq(''), metadata['accession'])
    if metadata['s'].duplicated().any() or metadata['accession'].duplicated().any():
        raise ValueError('Duplicate plotting label or accession. Inspect the metadata.')
    saved = pd.read_csv(archive / 's_change_cleaned_metadata.csv', keep_default_na=False)
    pd.testing.assert_frame_equal(metadata, saved)
    mapping = dict(zip(metadata['accession'], metadata['s']))

    original_tree = (source / 'sedi_bac_new3_final.treefile').read_text()
    tips = LEAF.findall(original_tree)
    tip_ids = [genome_id(tip) for tip in tips]
    if len(tip_ids) != len(set(tip_ids)) or set(tip_ids) != set(mapping):
        raise ValueError('Unique tree tips must match the metadata accessions.')
    cleaned_tree = LEAF.sub(lambda match: genome_id(match[1]), original_tree)
    tip_map = pd.DataFrame({'original_tip': tips, 'accession': tip_ids,
                            'display_label': [mapping[key] for key in tip_ids]})
    tables = []
    ani_path, aai_path = args.pair_files or (source / 'fastani_result.txt.gz', source / 'aai_all_vs_all.txt.gz')
    for path, saved_name, header in [
        (ani_path, 'fastani_result_renamed.txt', None),
        (aai_path, 'aai_all_vs_all_renamed.txt', 0),
    ]:
        table = pd.read_csv(path, sep='\t', header=header)
        if header is None:
            if table.shape[1] != 5:
                raise ValueError(f'{path.name}: expected the five-column FastANI table without a header')
        else:
            names = {re.sub(r'[\s_-]', '', str(col).lower()): col for col in table.columns}
            required = ('label1', 'label2', 'aai')
            if not all(name in names for name in required):
                raise ValueError(f'{path.name}: expected EzAAI columns Label 1, Label 2 and AAI')
            keys = [names[name] for name in required]
            table = table[keys + [col for col in table.columns if col not in keys]]
        scores = pd.to_numeric(table.iloc[:, 2], errors='raise')
        if table.empty or not scores.between(0, 100).all():
            raise ValueError(f'{path.name}: expected non-empty percentage values between 0 and 100')
        first, second = list(table.columns[:2])
        for col in [first, second]:
            # Convert each distinct filename once; fail on any unknown accession.
            lookup = {}
            for name in table[col].unique():
                accession = genome_id(name)
                if accession not in mapping:
                    raise ValueError(f'{path.name}: {accession} is absent from the 186-genome metadata')
                lookup[name] = mapping[accession]
            if set(lookup.values()) != set(mapping.values()):
                raise ValueError(f'{path.name}: column {col} does not contain all 186 genomes')
            table[col] = table[col].map(lookup)
        if table.duplicated([first, second]).any():
            raise ValueError(f'{path.name}: duplicate directional pair')
        if not args.pair_files:
            expected = pd.read_csv(archive / saved_name, sep='\t', header=header)
            pd.testing.assert_frame_equal(table, expected, check_exact=True)
        tables.append((table, saved_name, header is not None))

    out.mkdir(parents=True, exist_ok=False)
    metadata.to_csv(out / 's_change_cleaned_metadata.csv', index=False)
    (out / 'cleaned_tree.treefile').write_text(cleaned_tree)
    tip_map.to_csv(out / 'tip_map.tsv', sep='\t', index=False)
    print(f'Metadata and tree tips matched: {len(metadata)}')
    for table, name, has_header in tables:
        table.to_csv(out / name, sep='\t', header=has_header, index=False)
        status = 'new run, checked identifiers and scores' if args.pair_files else 'exact match to archive'
        print(f'{name}: {len(table):,} directional pairs, {status}')

if __name__ == '__main__':
    main()
