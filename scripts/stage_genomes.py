"""Prepare a requested analysis set from an unpacked NCBI dataset and named study MAG files."""
import argparse
import os
import re
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path, help='One versioned accession or MAG ID per line')
    parser.add_argument('study_fastas',type=Path,help='Files named <MAG_ID>.fna')
    parser.add_argument('ncbi_data',type=Path,help='Directory containing GCA_ or GCF_ folders')
    parser.add_argument('output',type=Path,help='New directory for links, use within the same project')
    a=parser.parse_args()
    ids=a.manifest.read_text().splitlines()
    if not ids or len(set(ids))!=len(ids): parser.error('Empty list or duplicate IDs')
    sources={}
    for ident in ids:
        if re.fullmatch(r'GC[AF]_\d+\.\d+',ident):
            files=list((a.ncbi_data/ident).glob('*_genomic.fna'))
        elif re.fullmatch(r'SRR\d+_bin\.\d+',ident):
            files=[a.study_fastas/(ident+'.fna')]
        else: parser.error('Unexpected identifier '+ident)
        if len(files)!=1 or not files[0].is_file() or not files[0].stat().st_size:
            parser.error('Missing or ambiguous FASTA for '+ident)
        sources[ident]=files[0].resolve()
    a.output.mkdir(parents=True, exist_ok=False)
    for ident,path in sources.items():
        (a.output/(ident+'.fna')).symlink_to(os.path.relpath(path,a.output))
    print(f'{len(sources)} linked genomes in {a.output}')
if __name__=='__main__': main()
