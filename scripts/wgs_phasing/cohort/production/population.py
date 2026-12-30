"""Read-only completion validation for the frozen human/chimp population worker."""
from functools import lru_cache, wraps
from hashlib import sha256
from pathlib import Path
import sys
from types import ModuleType


# These executable sources are recorded in the December 10 release manifest.
# Load the bytes just verified, without importing through a checkpoint-supplied path
# or creating/using .pyc files in the installed release.
SOURCE_SHA256 = {
    'run_session.py': '5f74a298584501a76c13b3796f1cb8956006e768357bf4ccc63b9bca8c7a3c9f',
    'run_cohort.py': '2be996b023c5259f5d0c3ebe3c1d3881c7f01df191531cdac3dd85707c44dcff',
    'code/production_population.py': 'fe7ed9f9b696c8f5448a4b05cbc7a9acb83cfbd6e96313ce1c0c5cdcb1839e1c',
    'code/population_support/phase_helpers.py': '28c8ecbd80d283d233c5ddf18190e908343eb3a0c0ff516f7fb064547b0600e3',
    'code/population_support/records.py': '143130a3b0bd3583fae66017a89c9075cbe049ba0ea2a6f82baf6ccf6a6cd83a',
}


class CheckUnavailable(Exception):
    """The frozen checker or its runtime cannot be established on this node."""


def _module(release, name):
    path = release / name
    data = path.read_bytes()
    if sha256(data).hexdigest() != SOURCE_SHA256[name]:
        raise CheckUnavailable(f'Installed {path} differs from the supported frozen source')
    obj = ModuleType(path.stem)
    obj.__file__ = str(path)
    exec(compile(data, str(path), 'exec'), obj.__dict__)
    return obj


def _with_dependency(release, name, dependency):
    """Temporarily supply the verified sibling import to a frozen source module."""
    key = dependency.__name__
    prior = sys.modules.get(key)
    sys.modules[key] = dependency
    try:
        return _module(release, name)
    finally:
        if prior is None:
            del sys.modules[key]
        else:
            sys.modules[key] = prior


@lru_cache(maxsize=2)
def producer_for(release):
    # Imports made by the verified source (notably pysam) must be read-only too.
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        support = ModuleType('population_support')
        support.phase_helpers = _module(release, 'code/population_support/phase_helpers.py')
        support.records = _module(release, 'code/population_support/records.py')
        return _with_dependency(release, 'code/production_population.py', support)
    except (ImportError, OSError) as exc:
        raise CheckUnavailable(f'Frozen population checker cannot load on this node: {exc}') from exc
    finally:
        sys.dont_write_bytecode = old


@lru_cache(maxsize=2)
def session_for(release):
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        cohort = _module(release, 'run_cohort.py')
        return _with_dependency(release, 'run_session.py', cohort)
    except (ImportError, OSError) as exc:
        raise CheckUnavailable(f'Frozen resource table cannot load on this node: {exc}') from exc
    finally:
        sys.dont_write_bytecode = old


def inspect_population(task, release, threads, producer=None):
    """Read the producer's saved output after recomputing its exact restart binding."""
    if task['engine'] != 'population' or task.get('imported_from'):
        raise ValueError('Expected a native population worker')
    request = task['request']
    if request.get('species') not in ('human', 'chimp'):
        raise ValueError('Expected a human/chimp population worker')
    receipt = Path(task['artifact'])
    if receipt.name != 'artifact.json':
        raise ValueError('Unexpected population artifact path')
    out = receipt.parent.resolve()
    p = producer if producer is not None else producer_for(release)
    if p.load(out.parent / 'request.json') != request:
        raise ValueError('On-disk worker request differs from scheduled population task')

    # Mirror production_population.run up to its completed-output branch. Calling
    # run() itself would create directories and could start work on partial jobs.
    resolved = p.resolve_calls(request)
    call_path = request.get('call_artifact') or request.get('artifacts', {}).get('call_artifact')
    if call_path:
        call = p.load(call_path)
        if (call.get('schema') == 'production_native_artifact_v1' and call.get('operation') == 'call'
                and (call.get('status') != 'complete' or call.get('contig', call.get('chrom')) != resolved['chrom'])):
            raise ValueError('Upstream native receipt is not the scheduled completed chromosome call')
    native = p.native_manifest(resolved['reference_manifest'])
    if native['species'] != resolved['species'] or resolved['chrom'] not in native['lengths']:
        raise ValueError('Request species/contig differs from native reference manifest')
    binding, hold = None, None
    try:
        binding = p.panel_binding(resolved, native)
    except p.PopulationHold as exc:
        hold = str(exc)
    expected = p.restart_binding(request, resolved, native, binding, hold, threads)
    saved = p.reuse_completed(out, expected)

    if saved.get('schema') != 'production_population_v1':
        raise ValueError('Unexpected population receipt schema')
    for key in ('sample', 'version', 'species', 'reference', 'reference_manifest', 'chrom', 'panel_model'):
        if saved.get(key) != resolved.get(key):
            raise ValueError(f'Population receipt differs from scheduled {key}')
    if saved.get('reference_manifest_sha256') != p.digest(resolved['reference_manifest']):
        raise ValueError('Population receipt reference manifest digest differs')
    qc = saved['validation']
    for key in ('records', 'phased_heterozygotes', 'phase_blocks', 'genotype_changes', 'nonphase_record_changes'):
        if type(qc.get(key)) is not int or qc[key] < 0:
            raise ValueError(f'Missing or invalid published population count {key}')
    if qc['genotype_changes'] or qc['nonphase_record_changes']:
        raise ValueError('Population publication reports changes to caller genotypes or non-phase fields')
    if (qc['phased_heterozygotes'] > qc['records'] or 2 * qc['phase_blocks'] > qc['phased_heterozygotes']
            or bool(qc['phase_blocks']) != bool(qc['phased_heterozygotes'])):
        raise ValueError('Published population counts disagree')
    result = saved.get('population_status')
    if result not in ('phased', 'held', 'no_shared_phase'):
        raise ValueError('Unknown published population result')
    if result == 'held' and not saved.get('held_reason'):
        raise ValueError('Held population publication lacks the producer reason')
    if result != 'phased' and qc['phased_heterozygotes']:
        raise ValueError('Held or no-shared-phase publication reports phased sites')
    return saved


def validate_population(task, release, threads):
    if not Path(task['artifact']).is_file():
        return None
    inspect_population(task, Path(release).resolve(), threads)
    return 'complete'


def wrap_validator(previous, release, threads):
    @wraps(previous)
    def validated(task):
        if task.get('engine') == 'population' and not task.get('imported_from'):
            return validate_population(task, release, threads)
        return previous(task)
    return validated
