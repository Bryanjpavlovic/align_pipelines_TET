#!/usr/bin/env python3
"""Bundle completed cohort summaries; large genomic outputs stay in sample folders."""
import argparse
import json
from pathlib import Path
import zipfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summaries', nargs='+', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    files = {}
    for path in args.summaries:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'Missing summary: {path}')
        if path.name in files:
            raise ValueError(f'Duplicate summary name: {path.name}')
        files[path.name] = path
    samples = []
    for name, path in files.items():
        if name.endswith('.summary.json'):
            value = json.loads(path.read_text())
            sample = value.get('sample')
            if not sample or name != sample + '.summary.json' or sample + '.summary.md' not in files:
                raise ValueError(f'Summary sample identity or markdown partner missing: {path}')
            samples.append(sample)
    if not samples:
        raise ValueError('No completed sample summaries supplied')
    with zipfile.ZipFile(args.output, 'w', zipfile.ZIP_DEFLATED) as archive:
        for name in sorted(files):
            archive.write(files[name], name)
        archive.writestr('CONTENTS.txt',
            'Native-reference calling/phasing summaries for: ' + ', '.join(sorted(samples)) + '\n'
            'Genomic BAM/VCF/gVCF files remain under samples/<sample>/.\n'
            'Completion is execution evidence, not independent variant/phasing accuracy validation.\n'
            'Ancestral-coordinate products are not created by this native-reference run.\n')
    print(f'Results: {args.output.absolute()}')


if __name__ == '__main__':
    main()
