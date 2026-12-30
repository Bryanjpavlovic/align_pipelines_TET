"""Verify and load the existing distribution without touching its files."""
import hashlib
import os
import sys

from job_submit import ARMS, PANEL, RELEASE_ID

RELEASE_HASH = 'c802cabe9b529021516d38c533b262ed1429d7beac957ecabd2ed1b3afa22a98'


def release_hash(directory):
    h = hashlib.sha256()
    for path in sorted(directory.rglob('*')):
        if path.is_symlink():
            raise ValueError(f'Redirected release member {path}')
        if path.is_file() and '__pycache__' not in path.parts and path.suffix != '.pyc':
            h.update(str(path.relative_to(directory)).encode() + b'\0')
            h.update(hashlib.sha256(path.read_bytes()).digest())
    return h.hexdigest()


def runtime_and_root(session, *, require_state=True):
    if session not in range(1, 5):
        raise ValueError('Expected a session from 1 to 4')
    release = PANEL/'deployments/wgs_phasing'/RELEASE_ID
    if not release.is_dir() or release.resolve() != release or release_hash(release) != RELEASE_HASH:
        raise ValueError(f'Installed production release is missing, redirected or changed at {release}')
    sys.dont_write_bytecode = True
    os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
    sys.path.insert(0, str(release))
    import run_session
    if run_session.RELEASE != release or run_session.release_hash() != RELEASE_HASH:
        raise ValueError('The loaded controller does not belong to this deployment')
    root = PANEL / 'production' / f"Session{session:02d}_{ARMS[session-1]}"
    state = root/'state.json'
    if root.resolve() != root or state.is_symlink() or (require_state and not state.is_file()):
        raise ValueError(f'Production run missing or redirected at {root}')
    return run_session, root
