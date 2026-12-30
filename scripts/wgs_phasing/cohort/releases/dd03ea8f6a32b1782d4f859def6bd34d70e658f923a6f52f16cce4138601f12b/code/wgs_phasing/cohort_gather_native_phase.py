"""Gather validated whole-contig native phase units and check their original caller."""
import argparse
from collections import Counter
import fcntl
import gzip
import hashlib
from itertools import groupby, zip_longest
import json
from pathlib import Path
import re
import tempfile

import pysam
import cohort_compose_phase as composer
from cohort_phase_variants import manifest
from records import PHASE, alleles, fmt, header, is_het

PRODUCTS = {'candidate.vcf.gz','candidate.vcf.gz.csi','metrics.json','block_decisions.tsv.gz','source_matches.jsonl.gz'}


def read(path):
    return json.loads(Path(path).read_text())


def native_order(spec):
    if composer.digest(spec['reference_manifest']) != spec['reference_manifest_sha256']:
        raise ValueError('Native manifest changed')
    m = manifest(spec['reference_manifest'])
    with open(spec['reference']+'.fai') as f:
        fai = {a[0]:int(a[1]) for line in f if (a:=line.rstrip().split('\t'))}
    order = m['nuclear_contigs']
    if (list(c for c in fai if c in set(order))!=order or
            any(fai.get(c)!=m['lengths'][c] for c in order) or m['species']!=spec['species']):
        raise ValueError('FASTA, manifest and requested native dictionary differ')
    if spec['sex'] not in ('male','female'):
        raise ValueError('Invalid sex in gather specification')
    return m, [c for c in order if not (spec['sex']=='female' and c==m['y_contig'])]


def verified_unit(path, spec, chrom, length):
    path=Path(path)
    receipt=read(path/'receipt.json')
    identity=receipt['identity']
    if identity['spec']!=spec or identity['chrom']!=chrom or identity['bounds']!=[0,length]:
        raise ValueError(f'Incompatible or partial chromosome unit {chrom}')
    if set(receipt['products'])!=PRODUCTS or receipt['products']!=composer.product_stamps(path):
        raise ValueError(f'Changed chromosome products {chrom}')
    if any(composer.stamp(row[0])!=row for row in identity['inputs']):
        raise ValueError(f'Changed native source for {chrom}')
    metric=read(path/'metrics.json')
    if metric['scope']['contig']!=chrom or metric['scope']['interval']!=[0,length]:
        raise ValueError(f'Unexpected unit scope {chrom}')
    return receipt, metric


def combined_header(paths, sample, reference):
    lines, columns, defs = [], None, {}
    for path in paths:
        meta, col=header(path,sample)
        if columns is not None and col!=columns:
            raise ValueError('Different sample columns')
        columns=col
        for line in meta:
            if line in lines:
                continue
            key=re.match(r'^##(INFO|FORMAT|FILTER|contig|ALT)=<ID=([^,>]+)',line)
            if key and key.groups() in defs:
                raise ValueError(f'Conflicting header definition {key.groups()}')
            if line.startswith('##fileformat=') and lines:
                raise ValueError('Incompatible VCF versions')
            if key:
                defs[key.groups()]=line
            lines.append(line)
    with open(reference+'.fai') as f:
        order={line.split('\t')[0]:i for i,line in enumerate(f)}
    contigs={k[1]:v for k,v in defs.items() if k[0]=='contig'}
    if set(contigs)-order.keys():
        raise ValueError('Foreign contig header')
    lines=[l for l in lines if not l.startswith('##contig=<')]
    return (''.join(lines+[contigs[c] for c in sorted(contigs,key=order.get)])+columns).encode()


def raw_stream(path):
    with gzip.open(path,'rb') as f:
        for line in f:
            if not line.startswith(b'#'):
                yield line


def fingerprint(lines):
    h=hashlib.sha256()
    count=0
    for line in lines:
        h.update(line)
        count+=1
    return [count,h.hexdigest()]


def write_gather(path, spec, units, order):
    samples=spec['sample']
    paths=[Path(units[c])/'candidate.vcf.gz' for c in order]
    streams={}
    with pysam.BGZFile(str(path),'wb') as dest:
        dest.write(combined_header(paths,samples,spec['reference']))
        for c,p in zip(order,paths):
            prefix=c.encode()+b'\t'
            h=hashlib.sha256()
            count=0
            for line in raw_stream(p):
                if not line.startswith(prefix) or not line.endswith(b'\n'):
                    raise ValueError(f'Wrong chromosome or truncated record at {p}')
                dest.write(line)
                h.update(line)
                count+=1
            streams[c]=[count,h.hexdigest()]
    pysam.tabix_index(str(path),preset='vcf',csi=True)
    return streams


def check_records(c, original, output, m, spec):
    """Verify all nonphase fields, physical ploidy routes, block membership and source counts."""
    sex_unit=c in (m['x_contig'],m['y_contig'])
    restricted=sex_unit and spec['sex']=='male'
    regions=m['par_intervals'].get(c,[]) if c==m['x_contig'] else []
    if restricted and c==m['x_contig'] and not regions:
        raise ValueError('Unqualified male X PARs')
    source_counts,ploidy,block_sizes=Counter(),Counter(),Counter()
    block_units={}
    raw=hashlib.sha256()
    caller_digest=hashlib.sha256()
    count=0
    for orig,new in zip_longest(original,output):
        if orig is None or new is None:
            raise ValueError(f'Changed record multiplicity on {c}')
        a,b=orig.split('\t'),new.split('\t')
        if len(a)!=10 or len(b)!=10 or a[:8]!=b[:8] or a[0]!=c:
            raise ValueError(f'Changed record/order at {c} row {count+1}')
        fa,fb=fmt(a),fmt(b)
        fields_a=set(a[8].split(':'))-PHASE
        fields_b=set(b[8].split(':'))-PHASE
        if fields_a!=fields_b or any(fa.get(k,'.')!=fb.get(k,'.') for k in fields_a):
            raise ValueError(f'Changed nonphase FORMAT at {c}:{a[1]}')
        if sorted(alleles(fa['GT']))!=sorted(alleles(fb['GT'])):
            raise ValueError(f'Changed genotype at {c}:{a[1]}')
        ps,source=fb['PS'],fb['PHS']
        phased='|' in fb['GT']
        if (phased!=(ps!='.') or phased!=(source not in ('INELIGIBLE','UNPHASED'))
                or any(fb.get(k,'.')!='.' for k in PHASE-{'GT','PHS','PS'})):
            raise ValueError(f'Inconsistent phase fields at {c}:{a[1]}')
        route='diploid'
        if restricted:
            start,end=composer.record_span(a)
            route=next((f'PAR{i+1}' for i,(l,r) in enumerate(regions) if l<=start and end<=r),'outside')
            ploidy[route+'_records']+=1
            if route=='outside' and (phased or fb['GT']!=fa['GT'] or source!='INELIGIBLE'):
                raise ValueError(f'Changed original GT or assigned phase outside diploid region at {c}:{a[1]}')
        if phased:
            if not is_het(fa['GT']) or a[6]!='PASS' or ',' in a[4]:
                raise ValueError(f'Ineligible input acquired phase at {c}:{a[1]}')
            if ps not in block_sizes:
                if int(ps)!=int(a[1]):
                    raise ValueError(f'PS is not first phased marker at {c}:{a[1]}')
                block_units[ps]=route
            if block_units[ps]!=route:
                raise ValueError(f'Block crosses native PARs on {c}')
            block_sizes[ps]+=1
            if restricted:
                ploidy[route+'_phased']+=1
        source_counts[source]+=1
        count+=1
        raw.update((new+'\n').encode())
        caller_digest.update((orig+'\n').encode())
    if any(n<2 for n in block_sizes.values()):
        raise ValueError(f'Singleton phase block on {c}')
    return dict(records=count,phased_sites=sum(block_sizes.values()),blocks=len(block_sizes),
                sources=dict(source_counts),routes=dict(ploidy),records_sha256=raw.hexdigest(),
                caller_records_sha256=caller_digest.hexdigest())


def validate_gather(path,spec,m,order,streams,source_metrics):
    actual={}
    for raw_c,lines in groupby(raw_stream(path),lambda b:b.split(b'\t',1)[0]):
        c=raw_c.decode()
        if c in actual:
            raise ValueError('Repeated chromosome in sequential gather')
        actual[c]=fingerprint(lines)
    nonempty=[c for c in order if streams[c][0]]
    if list(actual)!=nonempty or any(actual[c]!=streams[c] for c in actual):
        raise ValueError('Sequential gather order or content differs')
    master=spec['sources']['caller'].get('complete')
    if master:
        with pysam.TabixFile(master,index=str(composer.index_path(master))) as caller:
            if (set(caller.contigs)-set(m['nuclear_contigs']) or
                    [c for c in caller.contigs if c in streams]!=nonempty):
                raise ValueError('Original indexed caller and gathered native contig order or scope differ')
    result={}
    with pysam.TabixFile(str(path),index=str(path)+'.csi') as tab:
        if list(tab.contigs)!=nonempty:
            raise ValueError('CSI and native nonempty contig order differ')
        for c in order:
            owner=composer.source_for(spec,'caller',spec['sources']['caller'],c)
            original=composer.selected(owner,c,(0,m['lengths'][c]))
            record=check_records(c,original,tab.fetch(c) if c in actual else (),m,spec)
            if [record['records'],record['records_sha256']]!=streams[c]:
                raise ValueError(f'Indexed record stream differs on {c}')
            if any(record[k]!=v for k,v in source_metrics[c]['invariants'].items()):
                raise ValueError(f'Gather differs from validated chromosome metrics for {c}')
            result[c]=record
    return result


def gather(spec,units,omitted,dest):
    m,native=native_order(spec)
    if (not units or set(units)&set(omitted) or set(units)|set(omitted)!=set(native)
            or any(not reason for reason in omitted.values())):
        raise ValueError('Account for every expected native contig exactly once')
    order=[c for c in native if c in units]
    dest=Path(dest).resolve()
    dest.parent.mkdir(parents=True,exist_ok=True)
    receipts,metrics={},{}
    for c in order:
        receipts[c],metrics[c]=verified_unit(units[c],spec,c,m['lengths'][c])
    implementations=[r['identity']['implementation'] for r in receipts.values()]
    if any(x!=implementations[0] for x in implementations):
        raise ValueError('Different composer implementations in one gather')
    request=dict(spec=spec,omitted=omitted,units={c:dict(path=str(Path(units[c]).resolve()),
                 receipt_sha256=composer.digest(Path(units[c])/'receipt.json')) for c in order},
                 gather_sha256=composer.digest(__file__))
    with (dest.parent/(dest.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if dest.exists():
            published=read(dest/'receipt.json')
            if published['request']!=request or published['products']!=composer.product_stamps(dest):
                raise ValueError('Existing gather is incompatible or changed')
            return 'reused'
        with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.gather-') as temp:
            root=Path(temp)/'publish'
            root.mkdir()
            path=root/'candidate.vcf.gz'
            streams=write_gather(path,spec,units,order)
            observed=validate_gather(path,spec,m,order,streams,metrics)
            total=Counter()
            for row in observed.values():
                total.update({k:row[k] for k in ('records','phased_sites','blocks')})
            for c in order:
                if (composer.digest(Path(units[c])/'receipt.json')!=request['units'][c]['receipt_sha256']
                        or any(composer.stamp(row[0])!=row for row in receipts[c]['identity']['inputs'])):
                    raise ValueError(f'Unit or original inputs changed during gather for {c}')
            composer.save(root/'summary.json',dict(sample=spec['sample'],version=spec['version'],
                          expected_order=native,published_order=order,complete_nuclear=not omitted,
                          omitted=omitted,separate_mt=m['mt_contig'],contigs=observed,total=dict(total)))
            composer.save(root/'receipt.json',dict(request=request,products=composer.product_stamps(root)))
            root.rename(dest)
    return 'published'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spec',type=Path,required=True)
    parser.add_argument('--units',type=Path,required=True,help='JSON object with units {contig: directory} and omitted {contig: reason}')
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    roster=read(args.units)
    print(gather(read(args.spec),roster['units'],roster['omitted'],args.out))


if __name__=='__main__':
    main()
