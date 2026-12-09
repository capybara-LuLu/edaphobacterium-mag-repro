"""Match the paper's five BioSamples and check the FASTA statistics in Table 1."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile

META = Path(__file__).resolve().parents[1] / 'metadata' / 'study_mags.tsv'
# Table 1 gives number of scaffolds and total assembly size, including gaps.
STATS = {'SAMN57475136': (169, 3949141), 'SAMN57475137': (270, 4223346),
         'SAMN57475138': (150, 3776492), 'SAMN57475139': (172, 3964584),
         'SAMN57475140': (131, 3217348)}
BASES = frozenset(b'ACGTRYSWKMBDHVN')

def target_ids():
    with META.open() as src:
        return {r['assembly_biosample']: r['genome_id']
                for r in csv.DictReader(src, delimiter='\t')}

def matched(report, ids):
    found = {sample: set() for sample in ids}
    with report.open() as src:
        for line in src:
            if not line.strip():
                continue
            row = json.loads(line)
            sample = row.get('assemblyInfo', {}).get('biosample', {}).get('accession')
            if sample in found and re.fullmatch(r'GC[AF]_\d+\.\d+', row.get('accession','')):
                found[sample].add(row['accession'])
    result = {}
    for sample, accs in found.items():
        # For same-sample paired GenBank and RefSeq records use submitted GenBank.
        genbank = {acc for acc in accs if acc.startswith('GCA_')}
        choices = genbank or accs
        if len(choices) == 1:
            result[sample] = choices.pop()
        else:
            print(f'{sample}\t{ids[sample]}\t' + (', '.join(sorted(accs)) or '未找到'))
    if len(result) != len(ids):
        raise ValueError('待核查的样本如上。需要五个唯一对应的组装才能继续。')
    return result

def check_and_copy(sample, source, destination):
    count = size = current = 0
    digest = hashlib.sha256()
    opened = gzip.open if source.suffix == '.gz' else open
    with opened(source, 'rb') as src, destination.open('wb') as dst:
        for line in src:
            s = line.strip()
            if not s:
                continue
            if s.startswith(b'>'):
                if len(s) < 2 or (count and not current):
                    raise ValueError(f'空的 FASTA 记录: {source}')
                count += 1
                current = 0
            else:
                if not count or not set(s.upper()).issubset(BASES):
                    raise ValueError(f'不是核酸 FASTA: {source}')
                size += len(s)
                current += len(s)
            digest.update(line)
            dst.write(line)
    if not current or (count, size) != STATS[sample]:
        raise ValueError(f'{source}: 得到 {count} 条、{size} bp；论文为 {STATS[sample]}。请核对组装版本。')
    return count, size, digest.hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='action', required=True)
    select = sub.add_parser('select')
    select.add_argument('report', type=Path)
    select.add_argument('accessions', type=Path, help='new output file')
    for name in ['stage', 'local']:
        stage = sub.add_parser(name)
        stage.add_argument('source', type=Path)
        stage.add_argument('destination', type=Path, help='new five-genome output directory')
    a = p.parse_args()
    ids = target_ids()
    if a.action == 'select':
        found = matched(a.report, ids)
        a.accessions.parent.mkdir(parents=True, exist_ok=True)
        with a.accessions.open('x') as out:
            for sample, acc in found.items():
                print(sample, ids[sample], acc, sep='\t')
                print(acc, file=out)
        return
    if a.destination.exists():
        raise ValueError(f'输出目录已存在: {a.destination}。请使用新的目录名。')
    found = matched(a.source/'assembly_data_report.jsonl', ids) if a.action == 'stage' else {}
    a.destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.destination.parent) as staging:
        work = Path(staging)/'genomes'
        work.mkdir()
        for sample, mag in ids.items():
            if a.action == 'stage':
                prefix = a.source/found[sample]
                files = list(prefix.glob('*_genomic.fna')) + list(prefix.glob('*_genomic.fna.gz'))
            else:
                files = [f for suffix in ('.fa','.fna','.fasta','.fa.gz','.fna.gz','.fasta.gz') if (f := a.source/(mag+suffix)).is_file()]
            if len(files) != 1:
                raise ValueError(f'{mag}: 需要一份 FASTA，找到 {len(files)} 份。')
            stats = check_and_copy(sample, files[0], work/(mag+'.fna'))
            print(sample, mag, found.get(sample, 'local'), *stats, sep='\t')
        if a.destination.exists():
            raise ValueError(f'输出目录已存在: {a.destination}')
        os.rename(work, a.destination)
if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as e:
        raise SystemExit(str(e))
