"""Read existing trial logs for diagnostic reporting only."""
import json
import re

ORIGINAL_CODE = '2ab00d440f88951c0108d9fe7f4ea78b905e1c986ac3b16c6c7598649b15de5a'


def log_tail(path):
    with path.open('rb') as handle:
        handle.seek(max(0, path.stat().st_size - 65536))
        return handle.read().decode('utf-8', errors='replace')


def review(root):
    """Array indices are local to each submission. A log never overrides a receipt."""
    events = []
    checked = 0
    for sub in sorted((root / 'submissions').glob('run_*')):
        for table in sorted(sub.glob('trial[0-9]*.json')):
            try:
                rows = json.loads(table.read_bytes())
                if not isinstance(rows, list):
                    raise ValueError('invalid task table')
            except (OSError, ValueError) as error:
                print('Cannot inspect', table, error)
                continue
            for path in sorted((sub / 'logs').glob(table.stem + '-*_*.log')):
                match = re.fullmatch(r'trial\d+-(\d+_([0-9]+))\.log', path.name)
                if not match:
                    continue
                try:
                    k, task = rows[int(match[2])]
                    if (k != 'trial' or not isinstance(task, list) or len(task) != 3
                            or not all(isinstance(x, str) for x in task)):
                        raise ValueError('unrecognized trial key')
                    tail = log_tail(path)
                except (IndexError, ValueError, OSError, TypeError) as error:
                    print('Cannot inspect', path, error)
                    continue
                checked += 1
                if '_queue.Empty' in tail and any(x in tail for x in
                        ('output_queue.get(', 'call_variants.py', 'inference writer failed')):
                    symptom = '_queue.Empty'
                elif 'ERROR: Inference silent for ' in tail:
                    symptom = 'inference silence'
                else:
                    continue
                events.append(dict(job=match[1], task=task, file=str(path), symptom=symptom))
    return events, checked
