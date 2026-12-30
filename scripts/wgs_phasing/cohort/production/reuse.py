"""Classify an owned failed worker's current population publication without changing it."""
from pathlib import Path
import stat
import population


def check_reuse(task, state):
    """Ownership/attempt matching against live accounting is the caller's responsibility."""
    request = task.get('request')
    if (task.get('state') != 'failed' or task.get('engine') != 'population'
            or task.get('imported_from') or task.get('ownership_conflict')
            or not isinstance(request, dict) or request.get('species') not in ('human', 'chimp')
            or state.get('species') != request['species']):
        return 'not_applicable', 'Requires an owned failed native human/chimp population worker'
    if task.get('command'):
        return 'unavailable', 'Custom worker command: standard resource-to-thread binding cannot be established'
    artifact = task.get('artifact')
    if not isinstance(artifact, str) or not Path(artifact).is_absolute():
        return 'unavailable', 'Checkpoint does not identify an absolute publication path'
    receipt = Path(artifact)
    try:
        if not stat.S_ISREG(receipt.stat().st_mode):
            return 'invalid', f'Publication receipt is not a regular file: {receipt}'
    except FileNotFoundError:
        return 'not_applicable', f'No candidate publication receipt: {receipt}'
    except OSError as exc:
        return 'unavailable', str(exc)

    release = state.get('release')
    if not isinstance(release, str) or not Path(release).is_absolute():
        return 'unavailable', 'Checkpoint does not identify an absolute frozen release directory'
    try:
        release = Path(release).resolve(strict=True)
        runtime = population.session_for(release)
        threads = runtime.RESOURCES[task['resource']][0]
        if type(threads) is not int or threads < 1:
            return 'unavailable', 'Frozen resource table lacks a positive thread allocation for this task'
    except (OSError, RuntimeError, TypeError, KeyError, IndexError, population.CheckUnavailable) as exc:
        return 'unavailable', f'Cannot establish frozen release/resource binding: {exc}'
    try:
        saved = population.inspect_population(task, release, threads)
    except FileNotFoundError as exc:
        if exc.filename and Path(exc.filename).is_relative_to(release / 'code'):
            return 'unavailable', f'Installed producer dependency missing on this node: {exc}'
        return 'invalid', f'Population publication or required binding file missing: {exc}'
    except (NotADirectoryError, IsADirectoryError, ValueError, TypeError, KeyError, AttributeError, IndexError) as exc:
        return 'invalid', f'Population publication failed producer validation: {exc}'
    except (population.CheckUnavailable, OSError, RuntimeError) as exc:
        return 'unavailable', f'Producer check unavailable on this node: {exc}'
    qc = saved['validation']
    detail = (f"Frozen producer reuse passed; population_status={saved['population_status']}, "
              f"records={qc['records']}, phased_heterozygotes={qc['phased_heterozygotes']}, "
              f"phase_blocks={qc['phase_blocks']}, threads={threads}. "
              'Request, input and implementation bindings, paired receipts, VCF and CSI digests match.')
    if saved.get('held_reason'):
        detail += ' Held reason: ' + str(saved['held_reason'])
    return 'validated', detail
