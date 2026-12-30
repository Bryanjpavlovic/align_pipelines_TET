"""Independent sequential checks of the complete candidate and comparison to retained phase."""
from collections import Counter,defaultdict
from itertools import zip_longest
import json
from records import PHASE, alleles, fmt, header, is_het, key, rows

def invariant(master,candidate,chrom,sample,control=None,allow_empty=False):
    meta,col=header(master,sample)
    other,oc=header(candidate,sample)
    if col!=oc or not set(meta)<=set(other):
        raise ValueError('Caller header metadata lost')
    count,source,blocks=0,Counter(),Counter()
    called={}
    for a,b in zip_longest(rows(master,chrom),rows(candidate,chrom)):
        if a is None or b is None or a[:8]!=b[:8]:
            raise ValueError(f'Changed record/order/caller field near {(a or b)[:5]}')
        fa,fb=fmt(a),fmt(b)
        for tag in set(a[8].split(':'))|set(b[8].split(':')):
            if tag not in PHASE and (fa.get(tag,'.')!=fb.get(tag,'.') or
                (tag in a[8].split(':'))!=(tag in b[8].split(':'))):
                raise ValueError(f'Changed FORMAT/{tag} at {key(a)}')
        if sorted(alleles(fa['GT']))!=sorted(alleles(fb['GT'])):
            raise ValueError(f'Changed genotype at {key(a)}')
        if any(fb.get(k,'.')!='.' for k in PHASE-{'GT','PS','PHS'}):
            raise ValueError(f'Stale phase field at {key(a)}')
        phased='|' in fb['GT']
        if phased!=(fb['PS']!='.') or phased!=(fb['PHS'] not in ('UNPHASED','INELIGIBLE')):
            raise ValueError(f'Inconsistent output GT/PS/PHS at {key(a)}')
        if phased:
            if a[6]!='PASS' or not is_het(fa['GT']) or ',' in a[4]:
                raise ValueError(f'Ineligible output phase at {key(a)}')
            ps=int(fb['PS'])
            blocks[ps]+=1
            called[key(a)]=(ps,int(fb['GT'][0]),fb['PHS'])
        count+=1
        source[fb['PHS']]+=1
    if (not count and not allow_empty) or any(n<2 for n in blocks.values()):
        raise ValueError('Empty candidate or singleton phase sets')
    for ps in blocks:
        if ps<=0:
            raise ValueError('Invalid composite PS')
    if any(k[0]<v[0] for k,v in called.items()) or set(blocks)!={k[0] for k,v in called.items() if k[0]==v[0]}:
        raise ValueError('Composite PS does not name an assigned marker')
    return dict(records=count,sources=dict(source),blocks=len(blocks),phased_sites=len(called)),called

def raw_detail(row):
    f=fmt(row)
    return dict(pos=int(row[1]),ref=row[3],alt=row[4],id=row[2],qual=row[5],filter=row[6],info=row[7],
                genotype=sorted(alleles(f['GT'])),fields={k:v for k,v in f.items() if k not in PHASE})

def diagnostic(chrom,sample,paths,flags):
    bykey=defaultdict(list)
    for item in flags:
        bykey[tuple(item['key'])].append(item)
    wanted=set(bykey)
    if not wanted:
        return []
    pos={k[0] for k in wanted}
    byproduct={}
    for name,path in paths.items():
        group=defaultdict(list)
        for r in rows(path,chrom):
            if int(r[1]) in pos:
                group[int(r[1])].append(raw_detail(r))
        byproduct[name]=group
    out=[]
    for k in sorted(wanted):
        def matching(bucket):
            return [x for x in bucket if (x['ref'].upper(),x['alt'].upper())==k[1:]]
        def fingerprint(x):
            return json.dumps(x,sort_keys=True)
        original=Counter(map(fingerprint,matching(byproduct['CALLER'][k[0]])))
        entries=[]
        for v in bykey[k]:
            actual=Counter(map(fingerprint,matching(byproduct[v['product']][k[0]])))
            status=list(v['disposition'])
            if actual==original and sum(original.values())>1:
                status=['matching_duplicate_multiset_preserved_without_phase']
            elif sum(original.values())>1 and not v['phase_used']:
                def identity(rows):
                    return Counter((tuple(r['genotype']),r['filter']) for r in matching(rows))
                if identity(byproduct['CALLER'][k[0]])==identity(byproduct[v['product']][k[0]]):
                    status=['matching_duplicate_genotype_filter_multiset_withheld']
            entries.append(dict(v,disposition=status))
        out.append(dict(sample=sample,chrom=chrom,key=k,products=entries,
                        records_at_position={n:g[k[0]] for n,g in byproduct.items()}))
    return out
