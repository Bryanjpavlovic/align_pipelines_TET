"""Native relative calls and genotype-qualified autosomal family evidence."""
import argparse
from collections import Counter
from itertools import groupby
import json
from pathlib import Path
import subprocess
import sys
from aggregate import aggregate,safe_id
from records import DNA

def native_inputs(spec,chrom,root,threads):
    """One biological relative/version is shared by all families; serialize same contig publication."""
    import fcntl, tempfile
    import pysam
    sample=safe_id(spec['sample'])
    v=safe_id(spec['version'])
    safe_id(chrom)
    manifest=json.loads(Path(spec['reference_manifest']).read_text())
    if chrom not in manifest['autosomes']:
        raise ValueError('Family adapter currently qualified for autosomes')
    public=Path(root)/sample/v/'calls'/chrom
    public.parent.mkdir(parents=True,exist_ok=True)
    frozen=dict(spec=spec,chrom=chrom)
    def check(pair):
        for path in pair:
            with pysam.VariantFile(str(path)) as h:
                if list(h.header.samples)!=[sample] or h.header.contigs[chrom].length!=manifest['lengths'][chrom]:
                    raise ValueError('Native call identity or coordinate dictionary mismatch')
                if next(h.fetch(chrom),None) is None:
                    raise ValueError(f'Empty native product {path} {chrom}')
    with (public.parent/(chrom+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if public.exists():
            r=json.loads((public/'native.json').read_text())
            if r['frozen']!=frozen:
                raise ValueError('Relative input version changed')
            check(r['paths'])
            return r['paths']
        with tempfile.TemporaryDirectory(dir=public.parent) as tmp:
            work=Path(tmp)
            result=work/'publish'
            result.mkdir()
            if 'reuse' in spec:
                if spec['reuse']['reference']!=spec['reference'] or not spec['reuse']['accepted_identity']:
                    raise ValueError('Native call reuse needs qualified sample/reference')
                pair=[spec['reuse'][k] for k in ('vcf','gvcf')]
                check(pair)
            else:
                b=spec['batch']
                if any(b[k]!=spec[k] for k in ('sample','version','reference')) or b['assay']!='FamilyWGS':
                    raise ValueError('Relative version, reference, or assay mismatch')
                bam=aggregate(b,Path(root)/'aggregation',threads)
                prefix=work/sample
                caller=Path(__file__).resolve().parents[1]/'cohort_call_variants.py'
                subprocess.run([sys.executable,str(caller),'nuclear','--reference',spec['reference'],
                    '--sample',sample,'--chrom',chrom,'--bam',str(bam),'--reference-manifest',spec['reference_manifest'],
                    '--sex',spec['sex'],'--output-prefix',str(prefix),'--threads',str(threads)],check=True)
                pair=[]
                for suffix in ('.normalized.vcf.gz','.g.vcf.gz'):
                    p=Path(str(prefix)+suffix)
                    for item in work.glob(p.name+'*'):
                        item.rename(result/item.name)
                    pair.append(str(public/p.name))
                for f in work.glob(sample+'.calling.json'):
                    f.rename(result/f.name)
                check([result/Path(p).name for p in pair])
            (result/'native.json').write_text(json.dumps(dict(frozen=frozen,paths=pair),indent=2)+'\n')
            result.rename(public)
            return pair

class Cursor:
    """Keep all native records at a queried coordinate without per-site indexed seeks."""
    def __init__(self, records):
        self.groups=groupby(records,lambda r:r.pos)
        self.pos=None
        self.batch=[]
        self.advance()
    def advance(self):
        item=next(self.groups,None)
        self.pos,self.batch=(None,[]) if item is None else (item[0],list(item[1]))
    def at(self,pos):
        while self.pos is not None and self.pos<pos:
            self.advance()
        return self.batch if self.pos==pos else []

class Genotypes:
    def __init__(self,spec,chrom,stack,target_header):
        import pysam
        if spec['reference']!=target_header['reference']:
            raise ValueError('Family reference mismatch')
        self.sample=spec['sample']
        self.handles=[stack.enter_context(pysam.VariantFile(spec[k])) for k in ('vcf','gvcf')]
        for h in self.handles:
            if list(h.header.samples)!=[self.sample] or h.header.contigs[chrom].length!=target_header['length']:
                raise ValueError('Wrong family VCF sample/dictionary')
        self.sites=Cursor(self.handles[0].fetch(chrom))
        self.refblocks=(r for r in self.handles[1].fetch(chrom) if r.alts in (('<*>',),('<NON_REF>',)) and
                        r.samples[self.sample].get('GT')==(0,0) and tuple(r.filter)==('PASS',) and
                        all(r.samples[self.sample].get(tag)!=0 for tag in ('DP','MIN_DP') if tag in r.format))
        self.block=next(self.refblocks,None)

    def lookup(self,target):
        overlap=self.sites.at(target.pos)
        if overlap:
            if len(overlap)!=1:
                return None
            r=overlap[0]
            g=r.samples[self.sample].get('GT')
            if (r.alleles!=target.alleles or tuple(r.filter)!=('PASS',) or not g or len(g)!=2 or None in g
                or not set(g)<={0,1}):return None
            return tuple(g)
        while self.block is not None and self.block.stop<target.pos:
            self.block=next(self.refblocks,None)
        if self.block is not None and self.block.pos<=target.pos and self.block.stop>=target.stop:
            return (0,0)
        return None

def transmissions(child,mother,father):
    if mother is None and father is None:
        return None
    return {(m,f) for m in (mother or (0,1)) for f in (father or (0,1)) if sorted((m,f))==sorted(child)}

def family_phase(spec,chrom,outdir):
    """Output per-site transmissions and an optional target component after measured current compatibility."""
    import pysam
    from contextlib import ExitStack
    roles=spec['roles']
    target=spec['target']
    ts=roles[target]
    if target not in ('child','father','mother') or len({r['sample'] for r in roles.values()})!=len(roles):
        raise ValueError('Invalid or overlapping family roles')
    if 'child' not in roles or set(roles)-{'child','mother','father'} or len(roles)<2:
        raise ValueError('Use qualified direct roles. Grandparents are separate evidence.')
    manifest=json.loads(Path(spec['reference_manifest']).read_text())
    if chrom not in manifest['autosomes']:
        raise ValueError('Family adapter requires a qualified autosome')
    outdir.mkdir(parents=True,exist_ok=True)
    calls={}
    count=Counter()
    path=outdir/'transmissions.tsv.gz'
    import gzip
    policy=spec['identity_policy']
    if policy['min_callable']<1 or not 0<=policy['max_incompatible_fraction']<1 or not policy['basis']:
        raise ValueError('Missing authorized family compatibility criterion')
    with ExitStack() as stack, gzip.open(path,'wt') as out:
        out.write('chrom\tpos\tref\talt\tchild_GT\tmother_GT\tfather_GT\tstatus\ttransmitted_maternal_paternal\n')
        native=dict(reference=spec['reference'],length=manifest['lengths'][chrom])
        readers={role:Genotypes(r,chrom,stack,native) for role,r in roles.items()}
        th=stack.enter_context(pysam.VariantFile(ts['vcf']))
        for pos,grp in groupby(th.fetch(chrom),lambda r:r.pos):
            batch=list(grp)
            if len(batch)!=1:
                continue
            r=batch[0]
            if (tuple(r.filter)!=('PASS',) or len(r.alleles)!=2 or
                not all(DNA.fullmatch(a.upper()) for a in r.alleles)):continue
            g={role:reader.lookup(r) for role,reader in readers.items()}
            count['target_sites_examined']+=1
            pairs=None
            status='unknown_call'
            if all(v is not None for v in g.values()):
                pairs=transmissions(g['child'],g.get('mother'),g.get('father'))
                count['jointly_callable']+=1
                status='inconsistent' if not pairs else 'ambiguous' if len(pairs)>1 else 'unique_transmission'
                if len(pairs)==1 and set(g[target])=={0,1}:
                    m,f=next(iter(pairs))
                    k=(pos,r.ref,r.alts[0])
                    # For a heterozygous parent the transmitted homolog changes at meiosis.
                    # Keep those observations per site until independent segment boundaries are available.
                    if target=='child':
                        calls[k]=('FAMILY:'+chrom,m,'FAMILY')
                    count['target_informative_sites']+=1
            count[status]+=1
            def show(v):
                return '.' if v is None else '/'.join(map(str,v))
            out.write('\t'.join([chrom,str(pos),r.ref,r.alts[0],*[show(g.get(role)) for role in ('child','mother','father')],
                                status,','.join(show(v) for v in sorted(pairs or [])) or '.'])+'\n')
    qualified=(all(r.get('identity_qualified') is True for r in roles.values()) and
               bool(spec.get('relationship_qualified')) and count['jointly_callable']>=policy['min_callable'] and
               count['inconsistent']<=policy['max_incompatible_fraction']*count['jointly_callable'])
    if not qualified:
        calls.clear()
    return calls,dict(count,qualified=qualified,target_role=target,source=spec,
                      interpretation='Family consistency on native callable target sites; maternal allele first in child component.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['native','transmissions'])
    p.add_argument('spec',type=Path)
    p.add_argument('chrom')
    p.add_argument('out',type=Path)
    p.add_argument('--threads',type=int,default=4)
    a=p.parse_args()
    s=json.loads(a.spec.read_text())
    if a.action=='native':
        print(json.dumps(native_inputs(s,a.chrom,a.out,a.threads)))
    else:
        from optional import emit_component
        data,m=family_phase(s,a.chrom,a.out)
        emit_component(a.out,data,m,s['roles'][s['target']]['sample'],s['reference'],a.chrom,'FAMILY')
