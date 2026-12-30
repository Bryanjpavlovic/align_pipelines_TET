"""Build a read-only comparison of validation and candidate autosome results."""
import argparse
import csv
from datetime import date, datetime
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from types import SimpleNamespace
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

from . import __version__
from .inputs import (
    COUNTS, SOURCES, TABLES, _check_names, _check_phase, _require, _tsv, _unique,
    load_archives,
)

# The optional historical text describes a particular set of experiments, and
# must never be silently applied to other panel data. Hash the parsed rows so
# the old export and re-serialized tables are interchangeable.
HISTORY = ('history_chinobo', 'history_family', 'history_hic', 'history_orangutan',
           'history_panel', 'history_prior_model', 'history_revised_model')
HISTORY_SHA256 = 'c3c8e12c2886e0ded98216669addc2e2791480530961009e7bae0a699dea53b5'


def _read_export(path, history_only=False):
    """Only read known TSV members. Never extract the scripts in an old archive."""
    with ZipFile(path) as z:
        names = _check_names(z)
        tables = {k: _tsv(z, 'figdata/' + k + '.tsv') for k in HISTORY
                  if 'figdata/' + k + '.tsv' in names}
        if history_only or tables:
            encoded = json.dumps(tables, sort_keys=True).encode()
            _require(hashlib.sha256(encoded).hexdigest() == HISTORY_SHA256,
                     'The historical appendix requires the original seven history tables.')
        if not history_only:
            for k in TABLES:
                name = 'figdata/' + k + '.tsv'
                tables[k] = _tsv(z, name) if name in names else []
    return tables


def _validate_tables(tables):
    """Cross-check donor and chromosome totals, including replays of exported tables."""
    panel = _unique(tables['autosomal_panel'], lambda q: q['donor'], 'panel')
    _require(panel, 'Expected figdata/autosomal_panel.tsv in the figure bundle')
    pairs = _unique(tables['paired_donors'], lambda q: q['donor'], 'paired donors')
    updated = {d for d,q in panel.items() if q['version'] != 'previous'}
    _require(updated == pairs.keys(), 'Updated panel and paired donors disagree')
    versions = {panel[d]['version'] for d in updated}
    _require(not versions or versions in ({'DV40'}, {'GATK'}), 'Only one supported update per report')
    label = next(iter(versions), 'Original')
    key = lambda r: (r['donor'], r['chrom'])
    contigs = _unique(tables['autosomal_contigs'], key, 'autosomes')
    audits = _unique(tables['paired_chromosomes'], key, 'paired autosomes')
    _require({d for d,c in contigs} == panel.keys(), 'Panel and autosome donors disagree')
    _require({k for k in contigs if k[0] in updated} == audits.keys(),
             'Missing or unexpected paired autosome')
    for d,q in panel.items():
        rows = [r for (donor,_),r in contigs.items() if donor == d]
        _require(len(rows) == q['autosomes'] > 0, f'{d}: incomplete autosomes')
        _require(all(r['version'] == q['version'] and r['species'] == q['species'] for r in rows),
                 f'{d}: mixed versions or species')
        for r in rows:
            _check_phase({k:r[k] for k in COUNTS+SOURCES}, f"{d} {r['chrom']}")
        for k in COUNTS+SOURCES:
            _require(q[k] == sum(r[k] for r in rows), f'{d}: inconsistent total for {k}')
        for prefix in ('', 'old_'):
            n, a = q[prefix+'eligible'], q[prefix+'phased']
            rate = q[prefix+'yield_pct']
            _require((n and math.isclose(rate, 100*a/n)) or (not n and rate is None),
                     f'{d}: yield disagrees with counts')
        _require(0 <= q['source_20x'] <= q['source_10x'] <= 1, f'{d}: invalid breadth')
        if d not in updated:
            _require(all(q['old_'+k] == q[k] for k in COUNTS), f'{d}: unexpected change')
            continue
        u = pairs[d]
        _require(u.get('version',label) == label and u['autosomes'] == len(rows),
                 f'{d}: inconsistent update')
        _require(u.get('status'), f'{d}: missing release status')
        if label == 'DV40':
            _require(u.get('target_x') == 40, f'{d}: expected a DV40 sampling target of 40×')
        for r in rows:
            z = audits[key(r)]
            _require(z['passed'] is True and z['genotype_records_checked'] == z['new_records']
                     and all(z['new_'+k] == r[k] for k in COUNTS+SOURCES),
                     f"{d} {r['chrom']}: inconsistent audit")
        check = [arm+k for k in (*COUNTS, 'phased_snp', 'phased_indel', 'eligible_snp', 'links')
                 for arm in ('old_', 'new_')] + ['genotype_records_checked']
        for k in check:
            _require(u[k] == sum(audits[key(r)][k] for r in rows), f'{d}: paired {k} mismatch')
        for k in COUNTS:
            _require(q['old_'+k] == u['old_'+k] and q[k] == u['new_'+k], f'{d}: {k} mismatch')
    return label


def _write_tables(path, tables):
    path.mkdir()
    for table,rows in tables.items():
        if not rows:
            continue
        fields = list(dict.fromkeys(key for row in rows for key in row))
        with (path / (table + '.tsv')).open('w', encoding='utf-8', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
            w.writeheader()
            w.writerows(rows)


def _png(out, dpi):
    if dpi is None:
        return None
    dest = out / 'png'
    dest.mkdir()
    tool = shutil.which('pdftoppm')
    if tool is None:
        try:
            import pymupdf
        except ImportError as exc:
            raise ValueError('For PNGs install Poppler (pdftoppm) or PyMuPDF, or use --no-png.') from exc
    for file in sorted((out / 'vector').glob('*.pdf')):
        stem = dest / file.stem
        if tool:
            subprocess.run([tool, '-png', '-singlefile', '-r', str(dpi), str(file), str(stem)], check=True)
        else:
            with pymupdf.open(file) as pdf:
                pdf[0].get_pixmap(dpi=dpi, alpha=False).save(str(stem) + '.png')
    return 'pdftoppm' if tool else 'PyMuPDF'


def _fingerprint(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return dict(name=path.name, sha256=h.hexdigest())


def generate(args, out):
    from . import drawing, paired, panel, reference
    paths = {k: getattr(args, k).expanduser() for k in ('validation','coverage','update','tables','history')
             if getattr(args,k)}
    sources = {key:_fingerprint(path) for key,path in paths.items()}
    if args.tables:
        tables = _read_export(paths['tables'])
    else:
        tables = load_archives(paths['validation'], paths.get('coverage'), paths.get('update'))
        if args.history:
            tables.update(_read_export(paths['history'], history_only=True))
    label = _validate_tables(tables)
    rows = tables['autosomal_panel']
    for r in rows:
        _require(r['species'] in drawing.SP, f"Unknown group {r['species']}")
    rows.sort(key=lambda r:(drawing.SP.index(r['species']), r['source_x'] or 0, r['donor']))
    comparisons = tables['paired_donors']
    allowed = {'DV40':'PRELIMINARY LOCAL USE ONLY', 'GATK':'STAGED ONLY', 'Original':'REFERENCE'}
    hold = any(q.get('qc_passed') is False or q['status'] != allowed[label] for q in comparisons)
    status = 'HOLD' if hold else allowed[label]
    stem = 'Tet_Donor_QC_' + label
    ctx = SimpleNamespace(out=out, pdf=stem+'.pdf', panel=rows, paired=comparisons, tables=tables,
                          label=label, baseline='Original', mode=label.lower(), status=status,
                          hold=hold, date=args.date.isoformat())
    pages = drawing.draw(ctx, [('panel',panel.render), ('comparison',paired.render),
                               ('reference',reference.render)])
    _write_tables(out/'figdata', tables)
    raster = _png(out, args.dpi)
    stats = dict(version=__version__, date=ctx.date, inputs=sources, label=label, status=status,
                 historical_appendix=bool(tables.get('history_family')), donor_count=len(rows),
                 updated_donors=[q['donor'] for q in comparisons],
                 paired_autosomes=sum(q['autosomes'] for q in comparisons),
                 phased_sites=sum(q['phased'] for q in rows), eligible_sites=sum(q['eligible'] for q in rows),
                 paired_phased_snps_before=sum(q['old_phased_snp'] for q in comparisons),
                 paired_phased_snps_after=sum(q['new_phased_snp'] for q in comparisons),
                 genotype_checks=sum(q['genotype_records_checked'] for q in comparisons),
                 warnings=tables['update_warnings'], pages=pages, png_renderer=raster, dpi=args.dpi)
    (out/'run.json').write_text(json.dumps(stats, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    if sources != {k:_fingerprint(path) for k,path in paths.items()}:
        raise ValueError('An input changed while the figures were being generated. Retry on a stable export.')
    if not args.no_zip:
        files = sorted(f for f in out.rglob('*') if f.is_file())
        with ZipFile(out/(stem+'.zip'), 'x', compression=ZIP_DEFLATED) as z:
            for file in files:
                z.write(file, file.relative_to(out))
    return stem,stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--validation', type=Path, help='original phasing validation results ZIP')
    source.add_argument('--tables', type=Path, help='replot a saved figure ZIP from its figdata tables')
    parser.add_argument('--update', type=Path, help='complete DV40 or GATK results ZIP for paired figures')
    parser.add_argument('--coverage', type=Path, help='final-check ZIP for per-chromosome source depth')
    parser.add_argument('--history', type=Path, help='original figure ZIP for the fixed historical appendix')
    parser.add_argument('--out', type=Path, help='fresh output directory (default under the working directory)')
    parser.add_argument('--date', type=date.fromisoformat, default=date.today(), help='report date YYYY-MM-DD')
    parser.add_argument('--no-zip', action='store_true', help='skip the additional portable results ZIP')
    px = parser.add_mutually_exclusive_group()
    px.add_argument('--dpi', type=int, default=180, help='PNG resolution, 72 to 600 (default 180)')
    px.add_argument('--no-png', action='store_const', const=None, dest='dpi', help='only vector PDF and tables')
    parser.add_argument('--version', action='version', version=__version__)
    args = parser.parse_args()
    if args.tables and any((args.coverage,args.update,args.history)):
        parser.error('--tables is a standalone replay. Use --validation to analyze new archives.')
    if args.dpi is not None and not 72 <= args.dpi <= 600:
        parser.error('--dpi must be between 72 and 600')
    out = (args.out or Path(datetime.now().strftime('Tet_Donor_QC_%Y%m%d_%H%M%S'))).expanduser().absolute()
    try:
        if os.path.lexists(out):
            raise ValueError(f'Output already exists. Choose a fresh --out directory. {out}')
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent, prefix='.donor_qc_') as scratch:
            dest = Path(scratch)/'results'
            dest.mkdir()
            stem, stats = generate(args, dest)
            # Reserve a new directory exclusively. Never merge with a prior report.
            out.mkdir()
            try:
                dest.replace(out)
            except OSError:
                out.rmdir()
                raise
    except ImportError as exc:
        parser.exit(1, f'STOP {exc}. Install the plotting dependencies in donor_qc/requirements.txt.\n')
    except (OSError, ValueError, KeyError, TypeError, IndexError, BadZipFile, csv.Error, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'STOP {exc}\n')
    print(f"{stats['status']}  |  {stats['donor_count']} donors  |  {stats['paired_autosomes']} paired autosomes  |  {len(stats['pages'])} figures")
    print(out/(stem+'.pdf'))
    if not args.no_zip:
        print(out/(stem+'.zip'))
    if stats['warnings']:
        print('Review', out/'figdata/update_warnings.tsv')
    if stats['status'] == 'HOLD':
        parser.exit(2, 'HOLD. Review the QC decision before using any candidate.\n')
