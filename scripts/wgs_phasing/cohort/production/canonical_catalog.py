"""Bind a published PANPAN VCF to the fetch request while creating a fresh Session 3 plan."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile


def bind_catalog(tasks, root, release, mapping):
    """Prefer a VCF and its matching published index; preserve the worker's original fallbacks."""
    task = tasks.get('fetch_bonobo_panpan')
    if not task or task['state'] != 'pending':
        return
    request = task['request']
    template = Path(release) / 'inputs/session_bonobo_catalog.json'
    if request.get('catalog') != str(template):
        return
    catalog = json.loads(template.read_bytes())
    original = catalog['panpan_candidates']
    publications = mapping.get('paths', mapping)
    preferred = []
    for source in original:
        target = publications.get(source)
        if not target or not Path(target).is_absolute():
            continue
        if any(publications.get(source+suffix) == target+suffix for suffix in ('.csi', '.tbi')):
            preferred.append(target)
    if not preferred:
        return
    catalog['panpan_candidates'] = list(dict.fromkeys([*preferred, *original]))
    data = (json.dumps(catalog, indent=2, sort_keys=True) + '\n').encode()
    digest = hashlib.sha256(data).hexdigest()
    dest = Path(root) / 'inputs' / ('panpan_catalog.' + digest + '.json')
    # Link a complete temporary file into place without replacing a pinned catalog.
    # A conflicting destination only affects the choice of fetch paths.
    try:
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists():
            with tempfile.NamedTemporaryFile(dir=dest.parent, prefix='.panpan_catalog.', delete=False) as out:
                tmp = Path(out.name)
                try:
                    out.write(data)
                    out.flush()
                    os.fchmod(out.fileno(), 0o444)
                    try:
                        os.link(tmp, dest)
                    except FileExistsError:
                        pass
                finally:
                    tmp.unlink()
        if dest.is_symlink() or not dest.is_file() or dest.read_bytes() != data:
            raise ValueError(f'local catalog content differs at {dest}')
    except (OSError, ValueError) as exc:
        print(f'PANPAN will use the installed source paths: {exc}', file=sys.stderr, flush=True)
        return
    request['catalog'] = str(dest)
