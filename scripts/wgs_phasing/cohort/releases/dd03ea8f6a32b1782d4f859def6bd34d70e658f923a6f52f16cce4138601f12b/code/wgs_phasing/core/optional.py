"""Accepted evidence on one native autosome. All coordinates in output are VCF 1-based."""
import argparse
from collections import Counter,defaultdict,deque
import csv
import gzip
from itertools import groupby
import json
from pathlib import Path
import tempfile

from blocks import integrate
from records import Reference,header,is_het,key,fmt,product,rows,target_index,write_candidate

def emit_component(out,data,metrics,sample,reference,chrom,source):
    from round1 import write
    out.mkdir(parents=True,exist_ok=True)
    path=out/'component.tsv.gz'
    with gzip.open(path.with_suffix('.partial'),'wt') as f:
        f.write('pos\tref\talt\tblock\tfirst_allele\n')
        for (pos,ref,alt),(block,bit,_) in sorted(data.items()):
            f.write(f'{pos}\t{ref}\t{alt}\t{block}\t{bit}\n')
    path.with_suffix('.partial').replace(path)
    write(out/'component.json',dict(sample=sample,reference=reference,chrom=chrom,source=source,
                                    component=str(path.resolve()),sites=len(data),metrics=metrics))

def relative(spec,chrom,eligible):
    """Use upstream IBD intervals, never learn a boundary from a held-out target assembly."""
    import pysam
    s=spec
    data={}
    stats=Counter()
    ref=Path(s['reference'])
    if not s['relative'] or s['relative']==s['sample'] or not s['identity_qualified']:
        raise ValueError('Expected a distinct qualified relative')
    segments=sorted((x for x in s.get('segments',[]) if x['chrom']==chrom),key=lambda x:x['start0'])
    last=0
    with pysam.VariantFile(s['source_phase']) as v, pysam.FastaFile(str(ref)) as fasta:
        if list(v.header.samples)!=[s['relative']] or v.header.contigs[chrom].length!=fasta.get_reference_length(chrom):
            raise ValueError('Unexpected relative VCF sample or native dictionary')
        for i,seg in enumerate(segments):
            start,end=seg['start0'],seg['end0']
            if not last<=start<end<=fasta.get_reference_length(chrom):
                raise ValueError('Overlapping or invalid shared segments')
            last=end
            if (not seg.get('shared_haplotype_evidence') or seg.get('basis') not in ('phased_ibd','qualified_transmission')
                or not seg.get('independent_of_heldout') or seg.get('source_haplotype') not in (0,1)):
                stats['segments_without_qualified_support']+=1
                continue
            anchors={(a['pos'],a['ref'],a['alt']):a['shared_target_allele'] for a in seg['target_anchors']}
            matched=set()
            bad=False
            part={}
            for pos,grp in groupby(v.fetch(chrom,start,end),lambda r:r.pos):
                batch=list(grp)
                if len(batch)!=1:
                    continue
                r=batch[0]
                if r.pos<=start or r.stop>end or len(r.alleles)!=2 or tuple(r.filter)!=('PASS',):
                    continue
                k=(r.pos,r.ref.upper(),r.alts[0].upper())
                call=r.samples[s['relative']]
                gt=call.get('GT')
                if (k not in eligible or not call.phased or gt not in ((0,1),(1,0)) or
                        str(call.get('PS'))!=str(seg['source_block']) or call.get('PS') is None):continue
                bit=gt[seg['source_haplotype']]
                if k in anchors:
                    if anchors[k]!=bit:
                        bad=True
                    else:
                        matched.add(k)
                part[k]=(f'RELATIVE:{s["relative"]}:{i}:{seg["source_block"]}',bit,'RELATIVE')
            if bad or len(matched)<2 or matched!=set(anchors):
                stats['segments_with_unresolved_orientation']+=1
                continue
            stats['accepted_segments']+=1
            stats['qualified_anchors']+=len(matched)
            data.update(part)
    return data,dict(stats,qualified_anchors=stats['qualified_anchors'],relative=s['relative'],source=s)

def hic(spec,chrom,read_phase,eligible):
    """Vote on native physical-block orientation using independent curated contact molecules."""
    import pysam
    s=spec
    if (not s['identity_qualified'] or not s['protocol'] or not s['accepted_contact_filter'] or
        not s['identity_evidence'] or not s['library_id'] or s['assay']!='HiC'):
        raise ValueError('Expected a same-donor, protocol-qualified contact export')
    mincount=s['min_independent_contacts']
    if mincount<2 or s['min_mapq']<0 or s['min_baseq']<0:
        raise ValueError('Invalid contact quality criteria')
    markers={k[0]-1:(k,v) for k,v in read_phase.items() if k in eligible and len(k[1])==len(k[2])==1}
    votes=defaultdict(Counter)
    counts=Counter()
    def anchor(rec):
        hits=set()
        if rec.query_sequence is None or rec.query_qualities is None:
            return None
        for q,p in rec.get_aligned_pairs(matches_only=True):
            if p not in markers or rec.query_qualities[q]<s['min_baseq']:
                continue
            k,(block,hap,_) = markers[p]
            base=rec.query_sequence[q].upper()
            if base in k[1:]:
                hits.add((block,hap^int(base==k[2])))
        return next(iter(hits)) if len(hits)==1 else None
    # The accepted input declares molecule deduplication and complete name collation.
    # RG+QNAME is a template identifier, not independent evidence of PCR uniqueness.
    if not s['molecule_deduplication']:
        raise ValueError('Contact molecule independence unresolved')
    with pysam.AlignmentFile(s['name_collated_bam'],'rb') as bam:
        h=bam.header.to_dict()
        rg={v['ID']:v for v in h.get('RG',[])}
        if (not rg or any(v.get('SM')!=s['sample'] for v in rg.values()) or
            bam.get_reference_length(chrom)!=s['length'] or not s.get('name_collated')):
            raise ValueError('Expected name-collated, reference-matched, single-donor contacts')
        if h.get('HD',{}).get('SO')=='coordinate':
            raise ValueError('Coordinate-sorted BAM must first be name-collated')
        for qname,records in groupby(bam.fetch(until_eof=True),lambda r:r.query_name):
            primary=defaultdict(list)
            for r in records:
                if r.is_secondary or r.is_supplementary:
                    continue
                rid=r.get_tag('RG')
                if rid not in rg:
                    raise ValueError('Undeclared contact RG')
                primary[rid].append(r)
            for records in primary.values():
                counts['templates_examined']+=1
                if len(records)!=2 or {r.is_read1 for r in records}!={True,False} or any(
                   not r.is_paired or r.is_read1==r.is_read2 or r.is_unmapped or r.is_duplicate or r.is_qcfail or
                   r.mapping_quality<s['min_mapq'] or r.reference_name!=chrom for r in records):continue
                hit=[anchor(r) for r in records]
                if None in hit or hit[0][0]==hit[1][0]:
                    continue
                pair=tuple(sorted((hit[0][0],hit[1][0])))
                votes[pair][hit[0][1]^hit[1][1]]+=1
                counts['informative_templates']+=1
    graph=defaultdict(list)
    edges=[]
    for (a,b),v in votes.items():
        counts['block_pairs_observed']+=1
        if len(v)!=1 or sum(v.values())<mincount:
            counts['mixed_or_insufficient_pairs']+=1
            edges.append((a,b,v[0],v[1],'held'))
            continue
        bit=next(iter(v))
        graph[a].append((b,bit))
        graph[b].append((a,bit))
        edges.append((a,b,v[0],v[1],'edge'))
    visited=set()
    orientation={}
    bad_roots=set()
    for root in sorted(graph):
        if root in visited:
            continue
        component={root:0}
        queue=deque([root])
        bad=False
        while queue:
            node=queue.popleft()
            for other,rel in graph[node]:
                expected=component[node]^rel
                if other in component:
                    bad|=expected!=component[other]
                else:
                    component[other]=expected
                    queue.append(other)
        visited.update(component)
        if bad:
            bad_roots.add(root)
        orientation.update({k:(root,v) for k,v in component.items()})
    for (a,b),v in votes.items():
        if len(v)>1 and a in orientation and b in orientation and orientation[a][0]==orientation[b][0]:
            bad_roots.add(orientation[a][0])
    counts['contradictory_components']=len(bad_roots)
    orientation={k:v for k,v in orientation.items() if v[0] not in bad_roots}
    data={}
    for k,(block,bit,_) in read_phase.items():
        if block in orientation:
            root,flip=orientation[block]
            data[k]=('HIC:'+root,bit^flip,'HIC')
    return data,dict(counts,edge_votes=edges,source=s)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('spec',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    s=json.loads(a.spec.read_text())
    c=s['chrom']
    n=s['sample']
    out=a.out
    out.mkdir(parents=True,exist_ok=True)
    native_reference=Reference(s['reference'],c)
    manifest=json.loads(Path(s['reference_manifest']).read_text())
    if c not in manifest['autosomes'] or native_reference.length!=manifest['lengths'][c]:
        raise ValueError('Unsupported native autosome')
    header(s['vcf'],n)
    target=target_index(s['vcf'],c,native_reference)
    def component(path,label,complete=False):
        if not path:
            return {}
        return product(path,c,n,label,target,native_reference,complete)[0]
    read=component(s.get('reads'),'READ')
    pop=component(s.get('population'),'POPULATION')
    layers=[]
    for i,arm in enumerate(s.get('optional',[])):
        label=arm['type']
        if (arm['sample']!=n or arm['reference']!=s['reference'] or arm['version']!=s['version'] or
                arm['chrom']!=c or not arm['accepted_input']):raise ValueError('Optional evidence target/version mismatch')
        if label=='RELATIVE':
            data,m=relative(arm,c,target[1])
        elif label=='HIC':
            if arm['length']!=native_reference.length:
                raise ValueError('Contact chromosome dictionary mismatch')
            data,m=hic(arm,c,read,target[1])
        elif label=='FAMILY':
            from family import family_phase
            if arm['roles'][arm['target']]['sample']!=n or Path(arm['roles'][arm['target']]['vcf']).resolve()!=Path(s['vcf']).resolve():
                raise ValueError('Family target calls differ from the frozen batch')
            data,m=family_phase(arm,c,out/f'component{i}')
        elif label=='ASSEMBLY':
            if not arm['qualified_block_scope'] or not arm['coordinate_qualification']:
                raise ValueError('Unqualified assembly phase')
            data,m=component(arm['phase'],label),dict(source=arm)
        else:
            raise ValueError(f'Unsupported source {label}')
        data={k:(f'{i}:{v[0]}',v[1],label) for k,v in data.items() if k in target[1]}
        emit_component(out/f'component{i}',data,m,n,s['reference'],c,label)
        layers.append(data)
    calls,ledger=integrate(pop,read,layers)
    write_candidate(s['vcf'],out/'candidate.vcf',c,n,calls,target[1])
    from evaluate import invariant
    from round1 import write
    checked,_=invariant(s['vcf'],out/'candidate.vcf',c,n)
    write(out/'integration.json',dict(plan=s,invariants=checked,join_decisions=dict(Counter(row[1] for row in ledger))))

if __name__=='__main__':
    main()
