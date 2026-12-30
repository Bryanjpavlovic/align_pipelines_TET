"""Chromosome-local VCF access. Preserve the caller's original record text."""
from collections import Counter, defaultdict
from contextlib import contextmanager
from functools import lru_cache
from itertools import groupby
from pathlib import Path
import gzip
import re
import subprocess

DNA = re.compile(r'[ACGT]+\Z')
PHASE = {'GT', 'PS', 'PHS', 'PGT', 'PID', 'HP', 'PQ'}
def text_open(path):
    path = Path(path)
    return gzip.open(path, 'rt') if path.suffix in ('.gz', '.bgz') else path.open()

def header(path, sample):
    with text_open(path) as fh:
        lines = []
        for line in fh:
            if line.startswith('##'):
                lines.append(line)
            elif line.startswith('#CHROM\t') and line.rstrip('\n').split('\t')[9:] == [sample]:
                return lines, line
            else:
                break
    raise ValueError(f'Invalid single-sample VCF header, expected {sample} in {path}')

def rows(path, chrom):
    previous = 0
    with text_open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            r = line.rstrip('\n').split('\t')
            if len(r) != 10 or r[0] != chrom or not previous <= int(r[1]):
                raise ValueError(f'Invalid chromosome shard in {path} at {r[:2]}')
            previous = int(r[1])
            yield r

def fmt(r):
    return dict(zip(r[8].split(':'), r[9].split(':')))

def alleles(gt):
    return tuple(re.split(r'[/|]', gt))

def is_het(g):
    return g in ('0/1','1/0','0|1','1|0')

def key(r):
    return int(r[1]), r[3].upper(), r[4].upper()

def sequence(k):
    return bool(DNA.fullmatch(k[1]) and DNA.fullmatch(k[2]))

class Reference:
    def __init__(self, fasta, chrom):
        self.file = open(fasta, 'rb')
        with open(str(fasta)+'.fai') as f:
            self.length, self.start, self.bases, self.width = next(
                tuple(map(int, v[1:5])) for line in f if (v := line.split())[0] == chrom)

    @lru_cache(maxsize=16)
    def chunk(self, n):
        p = n * 65536
        end = min(p+65536, self.length)
        def offset(i):
            return self.start + i//self.bases*self.width + i%self.bases
        self.file.seek(offset(p))
        return b''.join(self.file.read(offset(end-1)-offset(p)+1).split()).decode().upper()

    def base(self, pos):
        if not 1 <= pos <= self.length:
            raise ValueError(f'Coordinate outside FASTA: {pos}')
        return self.chunk((pos-1)//65536)[(pos-1)%65536]

    def canonical(self, k):
        p, ref, alt = k
        if not sequence(k) or ref == alt:
            return k
        if p+len(ref)-1 > self.length or any(self.base(p+i) != b for i,b in enumerate(ref)):
            raise ValueError(f'Native reference mismatch at {k}')
        # Trim right, extend left through repeats for an empty allele, then trim left.
        while ref[-1] == alt[-1]:
            if min(len(ref),len(alt)) == 1:
                if p == 1:
                    break
                p -= 1
                ref, alt = self.base(p)+ref, self.base(p)+alt
            ref,alt=ref[:-1],alt[:-1]
        while min(len(ref),len(alt)) > 1 and ref[0] == alt[0]:
            p,ref,alt=p+1,ref[1:],alt[1:]
        return p,ref,alt

def target_index(path, chrom, reference):
    audited, eligible, repeated = Counter(), set(), set()
    canonical = {}
    count = 0
    for _, group in groupby(rows(path,chrom),lambda r:r[1]):
        batch=list(group)
        for r in batch:
            count += 1
            k=key(r)
            if not sequence(k) and (',' in k[2] or k[2] == '.'):
                continue
            ck=reference.canonical(k)
            if ck in canonical:
                repeated.add(ck)
            canonical[ck]=k
            if r[6]=='PASS' and is_het(fmt(r).get('GT')):
                audited[k]+=1
                if len(batch)==1 and sequence(k) and k[1]!=k[2]:
                    eligible.add(k)
    eligible.difference_update(canonical[ck] for ck in repeated)
    # Also exclude all other records in any equivalent, multiply represented locus.
    eligible={k for k in eligible if reference.canonical(k) not in repeated}
    return audited,eligible,canonical,repeated,count

def product(path, chrom, sample, label, target, reference, complete=True, route=None, destination_routes=None, check_label=False):
    """Reproduce raw audit flags independently of the safe propagation lookup."""
    audited,eligible,canonical,repeated,_=target
    header(path,sample)
    exact=Counter()
    seen=Counter()
    valid=Counter()
    held=defaultdict(set)
    evidence={}
    examples=defaultdict(list)
    previous_pos=None
    previous_dest=None
    for r in rows(path,chrom):
        k=key(r)
        position_repeated=k[0]==previous_pos
        if position_repeated and previous_dest in eligible:
            held[previous_dest].add('duplicate_source_coordinate')
            evidence.pop(previous_dest,None)
        previous_pos,previous_dest=k[0],None
        f=fmt(r)
        if k in audited:
            exact[k]+=1
            dest=k
        elif sequence(k):
            ck=reference.canonical(k)
            dest=None if ck in repeated else canonical.get(ck)
            if dest not in audited:
                continue
        else:
            continue
        previous_dest=dest
        if position_repeated and dest in eligible:
            held[dest].add('duplicate_source_coordinate')
        seen[dest]+=1
        if k!=dest:
            examples[dest].append(k)
        if not is_het(f.get('GT')):
            held[dest].add('source_genotype_incompatible')
            continue
        valid[dest]+=1
        if dest not in eligible or r[6]!='PASS' or position_repeated:
            continue
        if '|' not in f['GT'] or f.get('PS','.')=='.':
            continue
        source=f.get('PHS')
        if label in ('READ','POPULATION') and source!=label:
            raise ValueError(f'{path} {k}: phased PS has unexpected PHS {source}')
        if label=='CONTROL' and source not in ('READ','POPULATION'):
            raise ValueError(f'Unexpected control phase provenance at {k}: {source}')
        if check_label and source != label:
            raise ValueError(f'{path} {k}: expected {label} phase, found {source}')
        block = label + ':' + f['PS']
        if route is not None:
            unit = route(r)
            if unit is None or unit != destination_routes.get(dest):
                held[dest].add('outside_matching_diploid_interval')
                continue
            block = unit + ':' + block
        evidence[dest]=(block,int(f['GT'][0]),source or label)
    flags=[]
    for k,n in audited.items():
        reasons=held.get(k,set()).copy()
        if seen[k]!=1 or valid[k]!=1 or n!=1:
            evidence.pop(k,None)
        if exact[k]!=1 or seen[k]!=1 or k in held:
            if seen[k]==0:
                reasons.add('no_corresponding_record')
            elif n>1 and exact[k]==n and k not in eligible and valid[k]==n:
                reasons.add('duplicate_coordinate_preserved_unphased')
            elif seen[k]>1:
                reasons.add('ambiguous_source_quarantined')
            elif exact[k]==0:
                reasons.add('unique_reference_normalized_match')
            if n>1 and exact[k]!=n:
                reasons.add('caller_source_multiplicity_difference')
            if complete or seen[k]:
                flags.append(dict(key=k,product=label,caller_records=n,exact_source_records=exact[k],
                                  matching_source_records=seen[k],compatible_source_records=valid[k],
                                  legacy_flags=n if exact[k]!=1 else 0,disposition=sorted(reasons),
                                  alternative_keys=examples.get(k,[]),phase_used=k in evidence))
    return evidence,flags

def write_candidate(master, path, chrom, sample, assignments, eligible):
    meta,col=header(master,sample)
    if any(s.startswith('##FORMAT=<ID=PHS,') for s in meta):
        raise ValueError('Expected original caller VCF')
    with open(path,'w') as out:
        out.writelines(meta)
        if not any(s.startswith('##FORMAT=<ID=PS,') for s in meta):
            out.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Leftmost assigned heterozygote of this composite block">\n')
        out.write('##FORMAT=<ID=PHS,Number=1,Type=String,Description="Phase evidence or unphased status">\n')
        out.write('##WGS_phase_product=anchored_composite\n')
        out.write(col)
        for r in rows(master,chrom):
            k=key(r)
            f=fmt(r)
            gt=f['GT']
            for field in PHASE-{'GT','PHS','PS'}:
                if field in f:
                    f[field]='.'
            f['GT']=gt.replace('|','/')
            f['PS']='.'
            f['PHS']='UNPHASED' if k in eligible else 'INELIGIBLE'
            if k in assignments:
                ps,bit,source=assignments[k]
                if not is_het(gt) or k not in eligible:
                    raise ValueError(f'Assignment outside eligible genotype: {k}')
                f.update(GT=f'{bit}|{1-bit}',PS=str(ps),PHS=source)
            # Preserve missing trailing FORMAT fields as missing; never drop declarations.
            for field in r[8].split(':'):
                f.setdefault(field,'.')
            r[8]=':'.join(f)
            r[9]=':'.join(f.values())
            out.write('\t'.join(r)+'\n')
