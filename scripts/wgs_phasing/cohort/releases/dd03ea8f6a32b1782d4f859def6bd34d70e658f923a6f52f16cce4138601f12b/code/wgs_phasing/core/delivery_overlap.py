"""Compare sequenced templates across donor deliveries before duplicate marking."""
import base64
from collections import Counter, defaultdict
from contextlib import ExitStack
import fcntl
import hashlib
import heapq
from itertools import combinations, groupby
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

METHOD = 'template_overlap_v1'
MIN_DISTINCT = 32
MIN_PERCENT = 1
CLUSTER = re.compile(r'[A-Za-z0-9_-]+:[0-9]+:[A-Za-z0-9-]+:[0-9]+:[0-9]+:-?[0-9]+:-?[0-9]+')
# An instrument cluster includes instrument, run, flow cell, lane, tile and x/y.
# A public spot ID alone may be rewritten between deliveries.
class SourceOverlap(ValueError):
    def __init__(self, report):
        self.report = report
        labels = [f"{r['units']} ({r['decision']})" for r in report['pairs'] if r['decision'] != 'pass']
        super().__init__('Source delivery overlap: ' + ', '.join(labels))


def token(data):
    return base64.urlsafe_b64encode(hashlib.blake2b(data, digest_size=16).digest()).rstrip(b'=')


def file_key(path):
    p = Path(path).resolve()
    st = p.stat()
    return dict(path=str(p), bytes=st.st_size, mtime_ns=st.st_mtime_ns, ctime_ns=st.st_ctime_ns,
                device=st.st_dev, inode=st.st_ino)


def signature(qname, primary):
    parts = {}
    for r in primary:
        side = (4*int(r.is_paired)) + int(r.is_read1) + 2*int(r.is_read2)
        if side in parts:
            raise ValueError('Replayed or colliding primary template in a source read group: ' + str(qname))
        seq = r.get_forward_sequence()
        if seq is None:
            return None
        qualities = r.get_forward_qualities()
        parts[side] = (seq.upper().encode('ascii'), bytes(qualities) if qualities is not None else b'')
    if not parts:
        return None
    h = hashlib.blake2b(digest_size=16)
    for side, (seq, qual) in sorted(parts.items()):
        h.update(bytes([side]) + len(seq).to_bytes(4,'big') + seq + len(qual).to_bytes(4,'big') + qual)
    name = qname or ''
    native = re.sub(r'/[12]$', '', name.lstrip('@'))
    strong = bool(CLUSTER.fullmatch(native))
    name_id = token((native if strong else name).encode())
    complete = set(parts) == {5,6} and all(len(q)==len(s) and len(s)>=30 for s,q in parts.values())
    # More than one base-quality level and at least three bases limit low-information matches.
    rich = complete and all(len(set(s))>=3 and len(set(q))>=2 for s,q in parts.values())
    mode = (int(strong) + 2*int(complete) + 4*int(rich))
    return b'\t'.join([base64.urlsafe_b64encode(h.digest()).rstrip(b'='), name_id, str(mode).encode()]) + b'\n'


def catalogue(path, root, threads):
    import pysam
    initial = file_key(path)
    cache = Path(root)
    cache.mkdir(parents=True, exist_ok=True)
    identity = dict(method=METHOD, source=initial)
    key = hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    saved = cache/key
    with (cache/(key+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if saved.is_dir():
            info = json.loads((saved/'receipt.json').read_text())
            if info['identity'] != identity or info['bytes'] != (saved/'signatures.tsv').stat().st_size:
                raise ValueError('Changed source catalogue at ' + str(saved))
            return saved, info
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            started = time.monotonic()
            work = Path(tmp)
            published = work/'publish'
            published.mkdir()
            table = published/'signatures.tsv'
            stats = Counter()
            n = str(max(0,threads-1))
            with table.open('wb') as dest, subprocess.Popen(
                    ['sort','--buffer-size=128M','--temporary-directory='+str(work)],
                    stdin=subprocess.PIPE,stdout=dest,env=dict(os.environ,LC_ALL='C')) as sorter:
                with sorter.stdin as output, subprocess.Popen(
                        ['samtools','collate','-@',n,'-O','-u',str(path),str(work/'collate')],
                        stdout=subprocess.PIPE) as collated:
                    with collated.stdout as pipe, pysam.AlignmentFile(pipe,'rb') as bam:
                        for name, records in groupby(bam.fetch(until_eof=True), lambda r:r.query_name):
                            by_rg = defaultdict(list)
                            for r in records:
                                stats['bam_records'] += 1
                                if not (r.is_secondary or r.is_supplementary):
                                    if name and name != '*':
                                        by_rg[r.get_tag('RG')].append(r)
                                    else:
                                        stats['unresolved_qname_primary_records'] += 1
                            for primary in by_rg.values():
                                stats['primary_templates'] += 1
                                line = signature(name, primary)
                                if line is not None:
                                    output.write(line)
                                    stats['catalogued'] += 1
                                    mode = int(line[-2:-1])
                                    stats['complete_quality_pairs'] += int(bool(mode & 2))
                                    stats['informative_complete_pairs'] += int(bool(mode & 4))
                                else:
                                    stats['missing_sequence'] += 1
                    if collated.wait():
                        raise RuntimeError('Source BAM name collation failed')
                if sorter.wait():
                    raise RuntimeError('Source signature sort failed')
            if initial != file_key(path):
                raise ValueError('Source BAM changed during catalogue creation')
            with table.open('rb') as stream:
                h = hashlib.sha256()
                for chunk in iter(lambda: stream.read(1024*1024), b''):
                    h.update(chunk)
            info = dict(identity=identity, counts=dict(stats), bytes=table.stat().st_size, sha256=h.hexdigest(), elapsed_s=time.monotonic()-started)
            (published/'receipt.json').write_text(json.dumps(info,indent=2)+'\n')
            published.rename(saved)
        return saved, info


def entries(path, info, unit, stack):
    stream = stack.enter_context((path/'signatures.tsv').open('rb'))
    h, count = hashlib.sha256(), 0
    for line in stream:
        h.update(line)
        body, name, mode = line.rstrip(b'\n').split(b'\t')
        yield body, name, int(mode), unit
        count += 1
    if h.hexdigest()!=info['sha256'] or count!=info['counts'].get('catalogued',0):
        raise ValueError('Changed source signature catalogue: ' + str(path))


def compare(units, catalogs):
    pairs = {p:Counter() for p in combinations(range(len(units)),2)}
    eligible = Counter()
    with ExitStack() as stack:
        streams = [entries(p, info, i, stack) for i,(p,info) in enumerate(catalogs)]
        for body, matching in groupby(heapq.merge(*streams), lambda row:row[0]):
            seen, informative = Counter(), set()
            instrument, named = set(), set()
            for name, rows in groupby(matching,lambda row:row[1]):
                full, native = set(), set()
                for _, _, mode, unit in rows:
                    seen[unit] += 1
                    if mode & 4:
                        informative.add(unit)
                    if mode & 2:
                        full.add(unit)
                        if mode & 1:
                            native.add(unit)
                instrument.update(combinations(sorted(native),2))
                named.update(combinations(sorted(full),2))
            unique = {u for u in informative if seen[u]==1}
            eligible.update(unique)
            for pair in combinations(sorted(seen),2):
                counts = pairs[pair]
                counts['shared_content_keys'] += 1
                counts['shared_native_cluster_and_pair'] += int(pair in instrument)
                counts['shared_name_and_pair'] += int(pair in named)
                counts['shared_unique_informative_pairs'] += int(set(pair)<=unique)
    rows = []
    for (i,j), n in pairs.items():
        smaller = min(eligible[i],eligible[j])
        matches = n['shared_unique_informative_pairs']
        if n['shared_native_cluster_and_pair']:
            decision = 'repeated_instrument_cluster'
        elif n['shared_name_and_pair'] >= MIN_DISTINCT:
            decision = 'hold_repeated_names_and_content'
        elif matches >= MIN_DISTINCT and 100*matches >= MIN_PERCENT*smaller:
            decision = 'hold_content_overlap'
        else:
            decision = 'pass'
        rows.append(dict(units=[units[i],units[j]], decision=decision, counts=dict(n),
                         smaller_unique_informative_pairs=smaller))
    return dict(method=METHOD, pairs=rows, min_distinct=MIN_DISTINCT, min_percent=MIN_PERCENT,
                sources={u:dict(catalogue=str(p),**info) for u,(p,info) in zip(units,catalogs)})


def audit(batch, root, threads):
    units = batch['units']
    catalogs = [catalogue(u['bam'],root,threads) for u in units]
    result = compare([u['unit'] for u in units],catalogs)
    if any(r['decision']!='pass' for r in result['pairs']):
        raise SourceOverlap(result)
    return result
