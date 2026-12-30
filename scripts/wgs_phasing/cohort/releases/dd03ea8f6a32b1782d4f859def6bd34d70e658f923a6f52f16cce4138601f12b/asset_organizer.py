#!/usr/bin/env python3
"""Inventory and promote production assets, then retire verified inactive prototype directories."""
import argparse
import csv
import ctypes
import errno
import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

FINAL = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
PROTO = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization')
COHORT = Path('/mnt/beegfs/home/b/WGS_Cohort')
SESSIONS = [f'Session{i:02}' for i in range(1, 5)]
WRAY = ['Wray_BAM_Harvest_01', 'Wray_BAM_Permanent_04', 'Wray_BAM_Timing_02']
RAW = re.compile(r'\.(fastq|fq|sra|pod5|fast5)(\.gz|\.bz2|\.zst)?$', re.I)
def read(path):
    return json.loads(Path(path).read_text())

def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as temp:
        os.fchmod(temp.fileno(), 0o640)
        json.dump(value, temp, indent=2, sort_keys=True)
        temp.write('\n')
    os.replace(temp.name, path)

def checksum(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()

def remap_inputs(value, paths):
    """Replace exact known absolute path values in an in-memory fresh request."""
    if isinstance(value, list):
        return [remap_inputs(item, paths) for item in value]
    if isinstance(value, dict):
        return {k: remap_inputs(v, paths) for k, v in value.items()}
    return paths.get(value, value) if isinstance(value, str) else value

def part(value):
    value = str(value)
    if not re.fullmatch(r'[a-zA-Z0-9][A-Za-z0-9_.+-]*', value):
        raise ValueError(f'Invalid resource path component {value!r}')
    return value

@dataclass
class Group:
    key: str
    dest: Path
    files: dict = field(default_factory=dict)
    issues: list = field(default_factory=list)
    views: dict = field(default_factory=dict)
    def add(self, path, *, size=None, sha=None, mtime_ns=None, name=None):
        if path:
            path = Path(path)
            if not path.is_absolute() or '..' in path.parts:
                self.issues.append('expected absolute source: ' + str(path))
                return
            self.files[str(path)] = dict(name=name or path.name, size=size, sha=sha,mtime_ns=mtime_ns)
    def indexed(self, path, extensions):
        if not path:
            self.issues.append('source path missing')
            return
        self.add(path)
        indexes = [str(path) + ext for ext in extensions if Path(str(path) + ext).is_file()]
        if not indexes:
            self.issues.append('index missing for ' + str(path))
        for index in indexes:
            self.add(index)

def panel_group(groups, final, source_meta, model, chrom, *, clint=False):
    prefix = ('panels/chimp/C6007/' if clint else 'panels/chimp/') + part(model) + '/' + part(chrom)
    group = Group(prefix, final / 'resources' / prefix)
    groups.append(group)
    meta = Path(source_meta)
    if meta.is_file():
        try:
            doc = read(meta)
            group.indexed(doc.get('panel_file') or doc.get('vcf'), ('.tbi', '.csi'))
            group.add(doc.get('genetic_map'))
            group.views[str(meta)] = (meta.name, doc)
        except (OSError, ValueError, AttributeError) as exc:
            group.issues.append('invalid panel metadata: ' + str(exc))
    group.add(meta, name='original.' + meta.name)
    return group

def asset_groups(release, final, proto, cohort):
    m = read(release / 'inputs/cohort_sources.json')
    groups = []
    def add_group(key):
        g = Group(key, final / 'resources' / key)
        groups.append(g)
        return g
    receipt_hashes = {x['receipt']:x.get('receipt_sha256') for x in m['source_receipts']}
    seen_units = set()
    for sample, donor in m['samples'].items():
        for section in ('mapped_wgs', 'hic'):
            for row in donor.get(section, []):
                unit = row['unit']
                if unit in seen_units:
                    continue
                seen_units.add(unit)
                held = unit in m.get('held_external_source_units', {})
                category = 'held_alignments' if held else 'alignments'
                g = add_group('/'.join(map(part, [category, donor['species'], sample, unit])))
                g.add(row['bam'], size=int(row['bam_bytes']))
                g.add(row['bai'])
                for key in ('cluster_receipt', 'provenance_receipt'):
                    path = row.get(key)
                    if path:
                        g.add(path, sha=receipt_hashes.get(path))
        for lib in donor.get('project_libraries', []):
            retained = lib.get('reuse_bam')
            if retained:
                g = add_group('alignments/' + part(donor['species']) + '/' + part(sample) + '/' + part(lib['library_id']))
                g.add(retained['bam'])
                g.add(retained['bai'])
    for species, ref in m['cohort_references'].items():
        if not ref.get('fasta') or not ref.get('manifest'):
            continue
        g = add_group('references/' + part(species))
        for key in ('fasta','manifest','dict','calling_ploidy_tsv'):
            g.add(ref.get(key))
        g.add(ref['fasta'] + '.fai')
        if Path(ref['fasta']).with_suffix('.dict').exists():
            g.add(Path(ref['fasta']).with_suffix('.dict'))
    for pair in m.get('assembly_pairs', []):
        g = add_group('assemblies/' + part(pair['donor']) + '/haplotypes')
        for product in pair['products']:
            g.add(product['file'][0], size=product['bytes'])
        for row in m['source_receipts']:
            if row['unit'] == pair['unit']:
                g.add(row['receipt'])
    # These are the accepted Session01 r10 products. The bundle digest from
    # the original handoff verifies the source even with the Dec3 manifest.
    g = add_group('assemblies/JOS3C1/qualified_r10')
    directory = proto / 'Session01/runs/r10/jobs/context_JOS3C1/outputs'
    g.add(directory / 'qualified_bundle.json', sha='64457464ed01534430e2aad186b1c540b37f19af23c05e9de013a21ce88a5e17')
    for name in ('qualified.vcf.gz','genotype_callable.bed.gz','supported_phase.bed.gz','exclusions.bed.gz'):
        g.indexed(directory / name, ('.tbi','.csi'))
    for suffix in ('','.tbi','.csi'):
        candidate=directory/('context.bed.gz'+suffix)
        if candidate.is_file():
            g.add(candidate)
    config=release/'josephine_source.json'
    if config.is_file():
        for name, stamp in read(config)['products'].items():
            g.add(directory/part(name),size=stamp['bytes'],sha=stamp.get('sha256'),
                  mtime_ns=stamp.get('mtime_ns') if not stamp.get('sha256') else None)
    registry = read(release / 'code/population_support/panel_registry.json')
    for model, entries in registry['models'].items():
        for chrom, meta in entries.items():
            panel_group(groups, final, meta, model, chrom)
    clint = proto / 'Session02/runs/r09/jobs/clint_panels/outputs/clint_panels.json'
    catalog_group=Group('panels/chimp/C6007/catalog',final/'resources/panels/chimp/C6007/catalog')
    catalog_group.add(clint, name='original.'+clint.name)
    if clint.is_file():
        try:
            catalog=read(clint)
            for chrom, data in catalog['chromosomes'].items():
                for model, entry in data['panels'].items():
                    if model in registry['models'] and entry.get('metadata'):
                        panel_group(groups,final,entry['metadata'],model,chrom,clint=True)
            catalog_group.views[str(clint)]=(clint.name,catalog)
        except (OSError,ValueError,KeyError,TypeError,AttributeError) as exc:
            catalog_group.issues.append('invalid Clint catalog: '+str(exc))
    groups.append(catalog_group)
    human = cohort/'resources/human'
    g = add_group('panels/human/reference')
    g.indexed(human/'panel.bcf', ('.csi',))
    for source in sorted((human/'maps').glob('*.gmap.gz')):
        g = add_group('panels/human/maps/'+part(source.name.removesuffix('.gmap.gz')))
        g.add(source)
    return groups

def snapshot(path):
    s=path.stat()
    return (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)

def check_group(g):
    names = [f['name'] for f in g.files.values()] + [v[0] for v in g.views.values()]
    problems = list(g.issues)
    if len(names) != len(set(names)):
        problems.append('destination member collision')
    if not g.files:
        problems.append('no source files')
    for source, info in g.files.items():
        p=Path(source)
        if not p.is_file():
            problems.append('missing ' + source)
            continue
        if p.stat().st_size == 0 or (info['size'] is not None and p.stat().st_size != info['size']):
            problems.append('size differs ' + source)
        if info.get('mtime_ns') is not None and p.stat().st_mtime_ns!=info['mtime_ns']:
            problems.append('source modification time differs ' + source)
        if info['sha'] and checksum(p) != info['sha']:
            problems.append('checksum differs ' + source)
    return problems

def publish(g, previous_paths, apply):
    """Publish complete groups with one directory rename. All large members share source inodes."""
    receipt=g.dest/'promotion.json'
    if receipt.exists():
        saved=read(receipt)
        if saved['key'] != g.key or set(g.files) - set(saved['members']):
            raise ValueError('existing destination belongs to different inputs')
        # A promoted resource remains consumable even after its original is gone.
        for source, meta in saved['members'].items():
            p=g.dest/meta['name']
            if list(snapshot(p))!=meta['stamp'] or (Path(source).exists() and not p.samefile(source)):
                raise ValueError('changed promoted file ' + str(p))
        for name, sha in saved['views'].items():
            if checksum(g.dest/name) != sha:
                raise ValueError('changed canonical metadata ' + name)
        return 'published', saved['paths'], ''
    problems=check_group(g)
    if problems:
        return 'held', {}, ' | '.join(problems)
    if g.dest.exists() or g.dest.is_symlink():
        raise ValueError('destination occupied without promotion receipt')
    if not apply:
        return 'available', {}, ''
    g.dest.parent.mkdir(parents=True,exist_ok=True)
    temp = Path(tempfile.mkdtemp(prefix='.promote-',dir=g.dest.parent))
    try:
        os.chmod(temp, (temp.stat().st_mode & 0o2000) | 0o750)
        paths = {}
        members = {}
        for source, meta in g.files.items():
            p=Path(source).resolve(strict=True)
            before=snapshot(p)
            to=temp/meta['name']
            os.link(p,to)
            if before!=snapshot(to) or before!=snapshot(p):
                raise ValueError('source changed during promotion: ' + source)
            members[source]=dict(name=meta['name'],stamp=before)
            paths[source]=str(g.dest/meta['name'])
        views={}
        for source,(name,doc) in g.views.items():
            if g.key.endswith('/C6007/catalog'):
                required={str(entry[k]) for data in doc['chromosomes'].values()
                          for model,entry in data['panels'].items() if model in ('western','western_kevin')
                          for k in ('metadata','vcf') if entry.get(k)}
                if required - set(previous_paths):
                    raise ValueError('Clint panel member unavailable; catalog held')
            rewritten=remap_inputs(doc,{**previous_paths,**paths})
            write(temp/name,rewritten)
            views[name]=checksum(temp/name)
            paths[source]=str(g.dest/name)
        write(temp/'promotion.json',dict(key=g.key,paths=paths,members=members,views=views))
        os.rename(temp,g.dest)
        return 'published',paths,''
    finally:
        if temp.exists():
            shutil.rmtree(temp)

def list_trees(final, proto):
    for name in SESSIONS:
        yield final/name, proto/'archive/from_resource_root'/name, 'session'
        yield proto/name,None,'prototype'
    yield final/'Public_Donor_Assemblies',final/'resources/public_sources/assemblies','public'
    yield final/'PublicFusionDonors',final/'resources/public_sources/fusion_donors','public'
    for name in WRAY:
        yield proto/name,proto/'archive/wray'/name,'wray'

def inspect_tree(source):
    counts=Counter()
    issues=[]
    children=[]
    def onerror(exc):
        issues.append(str(exc))
    for root, dirs, files in os.walk(source, onerror=onerror, followlinks=False):
        root=Path(root)
        if root==source:
            children=sorted(dirs+files)
        for name in dirs+files:
            p=root/name
            if p.is_symlink():
                counts['symlinks']+=1
                link=os.readlink(p)
                # Validate lexical target both before and after the proposed
                # parent move. Relative links escaping this tree are deferred.
                if not os.path.isabs(link) and not Path(os.path.normpath(p.parent/link)).is_relative_to(source):
                    counts['external_relative_links']+=1
            elif p.is_dir():
                counts['directories']+=1
            elif p.is_file():
                counts['files']+=1
                counts['raw_reads']+=bool(RAW.search(name))
                if p.name.endswith(('.partial','.tmp','.incomplete')):
                    counts['incomplete_members']+=1
            else:
                counts['special_members']+=1
    return dict(counts=counts,children=children,errors=issues)

def state_references(path, needle):
    overlap=b''
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            combined=overlap+block
            if needle in combined:
                return True
            overlap=combined[-len(needle):]
    return False

def scheduler_guard():
    """Check visible Slurm job names, working directories and commands."""
    try:
        result=subprocess.run(['squeue','--noheader','--format=%i|%j|%Z|%o'],capture_output=True,text=True,check=True,timeout=30)
    except (OSError,subprocess.SubprocessError) as exc:
        return 'scheduler query unavailable: '+str(exc)
    for line in result.stdout.splitlines():
        if re.search(r'(WGS_Phasing|Tet_panel_Phasing|wgsp_|wgs_controller|phase_s0[1-4]|Wray_BAM|Session0[1-4]/)',line,re.I):
            return 'active project job '+line.split('|',1)[0]
    return ''

def file_id(path):
    st=path.stat()
    return [st.st_dev,st.st_ino]

def recover_move(source,dest,journal):
    """Finish the legacy link after an interrupted, journaled directory rename."""
    if not journal.is_file():
        return False
    plan=read(journal)
    if (plan.get('source'),plan.get('destination')) != (str(source),str(dest)):
        raise ValueError('move journal path mismatch')
    if not os.path.lexists(source) and dest.is_dir() and not dest.is_symlink():
        if file_id(dest)!=plan['identity']:
            raise ValueError('journaled relocated directory identity changed')
        os.symlink(str(dest),source)
    if source.is_symlink() and dest.is_dir() and source.samefile(dest):
        if file_id(dest)!=plan['identity']:
            raise ValueError('archived directory identity differs')
        return True
    return False

def exchange_directory(source,dest,journal):
    """Move an inactive directory and preserve its old name, with crash recovery."""
    dest.parent.mkdir(parents=True,exist_ok=True)
    if source.stat().st_dev!=dest.parent.stat().st_dev:
        raise ValueError('different filesystems; left in place')
    identity=file_id(source)
    plan=dict(source=str(source),destination=str(dest),identity=identity)
    if journal.exists():
        if read(journal)!=plan:
            raise ValueError('move journal already pins a different directory')
    else:
        write(journal,plan)
    # Where supported, exchange the original directory with a symlink pointing
    # to its future location. Old names then resolve throughout the operation.
    if os.path.lexists(dest):
        if not (dest.is_symlink() and os.readlink(dest)==str(dest)):
            raise ValueError('destination occupied')
    else:
        os.symlink(str(dest),dest)
    try:
        fn=getattr(ctypes.CDLL(None,use_errno=True),'renameat2',None)
        err=errno.ENOSYS
        if fn is not None:
            fn.argtypes=(ctypes.c_int,ctypes.c_char_p,ctypes.c_int,ctypes.c_char_p,ctypes.c_uint)
            if fn(-100,os.fsencode(source),-100,os.fsencode(dest),2)==0:
                err=0
            else:
                err=ctypes.get_errno()
        if err in (errno.ENOSYS,errno.EINVAL,errno.EOPNOTSUPP):
            # BeeGFS versions without RENAME_EXCHANGE. This runs only after
            # scheduler/state checks. Nothing is copied or deleted; the journal
            # lets a subsequent organize finish the short rename-to-link interval.
            dest.unlink()
            os.rename(source,dest)
            os.symlink(str(dest),source)
        elif err:
            raise OSError(err,os.strerror(err))
    except BaseException:
        if dest.is_symlink() and os.readlink(dest)==str(dest):
            dest.unlink()
        raise
    if not source.is_symlink() or not source.samefile(dest) or file_id(dest)!=identity:
        raise RuntimeError('directory move requires inspection: '+str(source))

def save_table(path,rows,columns):
    with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as f:
        os.fchmod(f.fileno(),0o640)
        w=csv.DictWriter(f,fieldnames=columns,delimiter='\t',extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    os.replace(f.name,path)

def published_groups(final, previous_paths):
    # Receipts remain authoritative for groups whose original metadata has
    # already been retired. Never scan gigabytes of alignment/sequence data.
    directory=final/'resources'
    folders={Path(value).parent for value in previous_paths.values() if Path(value).is_relative_to(directory)}
    for folder in sorted(folders):
        receipt=folder/'promotion.json'
        if not receipt.is_file():
            continue
        saved=read(receipt)
        if folder!=directory/saved['key']:
            continue
        yield Group(saved['key'],folder)

def organize(release,final,proto,cohort,mode):
    audit=final/'inventory'
    audit.mkdir(parents=True,exist_ok=True)
    with (audit/'organizer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        groups=asset_groups(release,final,proto,cohort)
        previous_file=audit/'asset_map.json'
        historical=read(previous_file).get('paths',{}) if previous_file.is_file() else {}
        keys={g.key for g in groups}
        for g in published_groups(final,historical):
            if g.key not in keys:
                groups.insert(0,g)
        mapped={}
        groups_report=[]
        for g in groups:
            try:
                status,paths,reason=publish(g,mapped,mode!='inventory')
            except (OSError,ValueError) as exc:
                status,paths,reason='held',{},str(exc)
            groups_report.append(dict(key=g.key,source_count=len(g.files),destination=str(g.dest),status=status,reason=reason))
            mapped.update(paths)
        # Map aliases can share a source (for example a map reused by two
        # panels). Any one published alias has the same file content.
        if mode!='inventory':
            write(previous_file,dict(schema='phasing_asset_map_v1',paths=mapped))
        trees=[]
        guard=scheduler_guard() if mode=='organize' else ''
        states = [*final.glob('Production*/state.json'),*proto.glob('Production*/state.json'),*final.glob('production/*/state.json')]
        for src,dst,kind in list_trees(final,proto):
            row=dict(source=str(src),destination=str(dst or ''),kind=kind)
            journal=audit/'moves'/(kind+'_'+src.name+'.json')
            if mode=='organize' and dst and journal.is_file():
                recover_move(src,dst,journal)
            if src.is_symlink():
                row.update(status='compatibility_link' if dst and src.resolve()==dst else 'existing_link',target=os.readlink(src))
            elif not src.is_dir():
                row.update(status='absent')
            else:
                data=inspect_tree(src)
                row.update(data)
                counts=data['counts']
                reasons=[]
                if data['errors'] or counts.get('special_members') or counts.get('external_relative_links'):
                    reasons.append('unreadable/special member or external relative symlink')
                if counts.get('incomplete_members'):
                    reasons.append('incomplete work present')
                if kind!='public' and counts.get('raw_reads'):
                    reasons.append('raw reads in prototype tree')
                if kind=='session':
                    known={'runs','continuations','deployments','handoffs','logs','scripts','source','results','inputs','work','outputs','archive','code','status','jobs'}
                    if any(c not in known and not c.endswith(('.md','.json','.sh','.py','.zip','.tsv','.log')) for c in data['children']):
                        reasons.append('mixed/unclassified top-level contents')
                if kind=='wray' and not all(c.endswith(('.md','.json','.py','.sh','.log','.zip','.tsv','.sbatch')) or c in {'logs','scripts','timing','reports'} for c in data['children']):
                    reasons.append('mixed Wray inputs or non-administrative outputs')
                for g,gr in zip(groups,groups_report):
                    if kind!='public' and gr['status']=='held' and any(Path(p).is_relative_to(src) for p in g.files):
                        reasons.append('unpromoted dependent resource '+g.key)
                        break
                if any(state_references(s,os.fsencode(src)) for s in states):
                    reasons.append('referenced by existing production state')
                if kind=='prototype':
                    row['status']='retain_prototype_workspace'
                elif reasons or guard:
                    row.update(status='retain',reason=' | '.join(reasons+[guard] if guard else reasons))
                elif mode!='organize':
                    row['status']='eligible_for_archive' if kind!='public' else 'eligible_for_relocation'
                else:
                    try:
                        exchange_directory(src,dst,journal)
                        row['status']='relocated_with_compatibility_link'
                    except (OSError,ValueError,AttributeError) as exc:
                        row.update(status='retain',reason=str(exc))
            trees.append(row)
        write(audit/'organization.json',dict(schema='phasing_organization_v1',mode=mode,resource_groups=groups_report,trees=trees))
        save_table(audit/'resources.tsv',groups_report,['key','status','destination','source_count','reason'])
        save_table(audit/'directories.tsv',trees,['source','destination','kind','status','reason','target','counts','children'])
    return dict(mode=mode,resource_groups=dict(Counter(x['status'] for x in groups_report)),
                directories=dict(Counter(x['status'] for x in trees)),inventory=str(audit))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('inventory','promote','organize'))
    p.add_argument('--release',type=Path,required=True,help='Science engine package containing inputs/cohort_sources.json and code/population_support')
    args=p.parse_args()
    if not FINAL.is_dir() or not PROTO.is_dir():
        p.error('Expected BeeGFS phasing resource and prototype roots are not mounted')
    print(json.dumps(organize(args.release.resolve(),FINAL,PROTO,COHORT,args.action),indent=2))
if __name__=='__main__':
    main()
