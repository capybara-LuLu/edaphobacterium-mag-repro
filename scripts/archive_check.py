"""Read archived spreadsheets and verify the five study MAGs; read-only."""
import argparse
import csv
from pathlib import Path
from _xlsx_io import iter_xlsx_dicts as rows

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    args = parser.parse_args()
    supp = args.raw / '5.27提交的' / 'Supplementary materials'
    refs = Path(__file__).resolve().parent.parent / 'metadata'
    with (refs/'study_mags.tsv').open() as f:
        mags = list(csv.DictReader(f, delimiter='\t'))
    qc = {r['accession'].removesuffix('.fa'): r for r in rows(next(supp.glob('S1-*.xlsx'))) if r['accession']}
    gunc = {r['Genome']: r for r in rows(next(supp.glob('S8-*.xlsx'))) if r['Genome']}
    with (refs/'gunc_study_mags.tsv').open() as f:
        v2 = {r['genome']: r for r in csv.DictReader(f,delimiter='\t')}
    print('MAG                 CheckM2 complete%  contam%    GUNC CSS  pass')
    for m in mags:
        id_ = m['genome_id']
        q, g = qc[id_], gunc[id_]
        for key in ('n_genes_called','n_genes_mapped','n_contigs','clade_separation_score','contamination_portion'):
            if float(g[key]) != float(v2[id_][key]):
                raise ValueError(f'S8/V2 mismatch: {id_} {key}')
        if str(g['pass.GUNC']).lower() != v2[id_]['pass.GUNC'].lower():
            raise ValueError(f'GUNC status mismatch: {id_}')
        print(f"{id_:21}   {float(q['checkm2_completeness']):>5.2f}       {float(q['checkm2_contamination']):>5.2f}      {g['clade_separation_score']:.2f}  {g['pass.GUNC']}")
    print(f'S1: {len(qc)} distinct genome IDs. V2 / S8: {len(mags)} matched study MAGs.')

if __name__ == '__main__':
    main()
