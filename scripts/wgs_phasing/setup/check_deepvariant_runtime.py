#!/usr/bin/env python3
"""Validate the separately installed native DeepVariant 1.10 runtime.

This is an installation check, never a production workflow stage. Forward passes
use synthetic zero arrays; they do not measure variant-calling accuracy.
"""
from __future__ import annotations

import argparse
from importlib import metadata
import json
import os
from pathlib import Path
import subprocess
import sys

EXPECTED = {
    'tensorflow': '2.16.1',
    'tf-keras': '2.16.0',
    'keras': '3.12.0',
    'numpy': '1.26.4',
    'protobuf': '4.21.9',
    'pysam': '0.20.0',
    'Pillow': '9.5.0',
    'ipython': '8.22.2',
    'intervaltree': '3.1.0',
    'sortedcontainers': '2.1.0',
    'jax': '0.4.35',
    'jaxlib': '0.4.35',
    'ml-dtypes': '0.4.1',
}
EXPECTED_CONFLICT = (
    'tensorflow 2.16.1 has requirement ml-dtypes~=0.3.1, '
    'but you have ml-dtypes 0.4.1.'
)


def check_probabilities(values, rows, label, np):
    array = np.asarray(values)
    if array.shape != (rows, 3):
        raise ValueError(f'{label}: expected {(rows, 3)} probabilities, got {array.shape}')
    if not np.isfinite(array).all():
        raise ValueError(f'{label}: non-finite probabilities')
    if np.any(array < 0) or np.any(array > 1):
        raise ValueError(f'{label}: probabilities outside [0, 1]')
    if not np.allclose(array.sum(axis=1), 1.0, rtol=1e-5, atol=1e-6):
        raise ValueError(f'{label}: probabilities do not sum to one')
    print(f'{label}: PASS {array.shape}, first row {array[0].tolist()}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--models', type=Path,
                        help='Installed/staged models directory containing wgs and wgs_small')
    args = parser.parse_args()
    if sys.version_info[:2] != (3, 10):
        raise ValueError(f'Expected Python 3.10, got {sys.version.split()[0]}')
    temporary = Path(os.environ.get('TMPDIR', ''))
    if not temporary.is_absolute() or not temporary.is_dir():
        raise ValueError('Caller must provide an existing absolute TMPDIR in its owned setup tree')
    temporary = temporary.resolve()
    if temporary == Path('/tmp') or Path('/tmp') in temporary.parents:
        raise ValueError('This installation check must not use /tmp')
    os.environ['TMPDIR'] = os.environ['TMP'] = os.environ['TEMP'] = str(temporary)
    for variable, suffix in (
        ('XDG_CACHE_HOME', 'cache'), ('KERAS_HOME', 'keras'),
        ('MPLCONFIGDIR', 'matplotlib'), ('TFHUB_CACHE_DIR', 'tfhub'),
        ('JAX_COMPILATION_CACHE_DIR', 'jax'),
    ):
        os.environ[variable] = str(temporary / suffix)
    # Match the official small-model source and the selected CPU-only deployment.
    os.environ['KERAS_BACKEND'] = 'jax'
    os.environ['TF_USE_LEGACY_KERAS'] = '1'
    os.environ['CUDA_VISIBLE_DEVICES'] = '-1'
    os.environ['PYTHONNOUSERSITE'] = '1'
    for variable in ('TF_NUM_INTRAOP_THREADS', 'TF_NUM_INTEROP_THREADS',
                     'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(variable, '1')
    versions = {name: metadata.version(name) for name in EXPECTED}
    mismatch = {name: (versions[name], wanted) for name, wanted in EXPECTED.items()
                if versions[name] != wanted}
    if mismatch:
        raise ValueError(f'Unexpected runtime versions (observed, required): {mismatch}')
    print('Python:', sys.version.split()[0], 'at', sys.executable, flush=True)
    print('Runtime versions:', json.dumps(versions, sort_keys=True), flush=True)

    import importlib
    for name in ('absl', 'etils.epath', 'ml_collections', 'pysam', 'PIL',
                 'IPython', 'intervaltree', 'psutil', 'six', 'tf_keras'):
        importlib.import_module(name)
    import numpy as np
    import tensorflow as tf
    import keras
    import jax
    if keras.backend.backend() != 'jax':
        raise ValueError('The small-model Keras backend must be JAX')
    if not any(device.platform == 'cpu' for device in jax.devices()):
        raise ValueError('JAX CPU execution is unavailable')
    print('Runtime imports and JAX CPU backend: PASS', flush=True)

    check = subprocess.run([sys.executable, '-m', 'pip', 'check'], text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           check=False)
    if check.returncode == 0:
        print('Dependency metadata: no conflicts', flush=True)
    elif check.returncode == 1 and check.stdout.strip() == EXPECTED_CONFLICT:
        print('Known upstream dependency metadata exception:', EXPECTED_CONFLICT, flush=True)
        print('TensorFlow 2.16.1 and upstream JAX 0.4.35 have incompatible ml-dtypes '
              'metadata constraints. Only this explicitly selected exception is accepted; '
              'model execution is checked separately when --models is supplied.', flush=True)
    else:
        raise ValueError(f'Unexpected dependency failure ({check.returncode}):\n{check.stdout}')

    if args.models:
        models = args.models.expanduser().resolve()
        info = json.loads((models / 'wgs' / 'model.example_info.json').read_text())
        if info.get('version') != '1.10.0':
            raise ValueError('Expected official DeepVariant 1.10.0 model metadata')
        shape = info.get('shape')
        if (not isinstance(shape, list) or len(shape) != 3
                or any(not isinstance(n, int) or n < 1 for n in shape)):
            raise ValueError(f'Invalid WGS example shape: {shape!r}')
        # The official inference loader uses compile=False: training-only metrics
        # in the saved model are not needed for prediction.
        small = keras.models.load_model(models / 'wgs_small' / 'model.keras', compile=False)
        input_shape = small.input_shape
        if (not isinstance(input_shape, tuple) or len(input_shape) != 2
                or not isinstance(input_shape[1], int) or input_shape[1] < 1):
            raise ValueError(f'Unexpected small-model input shape: {input_shape!r}')
        small_output = small.predict(np.zeros((2, input_shape[1]), dtype=np.float32),
                                     batch_size=2, verbose=0)
        check_probabilities(small_output, 2, 'Official WGS small model / JAX', np)
        large = tf.saved_model.load(str(models / 'wgs'))
        serving = large.signatures['serving_default']
        inputs = serving.structured_input_signature[1]
        if len(inputs) != 1:
            raise ValueError(f'Expected one WGS model input, got {list(inputs)}')
        name, specification = next(iter(inputs.items()))
        if specification.shape.as_list()[1:] != shape:
            raise ValueError('SavedModel input shape differs from its example metadata')
        outputs = serving(**{name: tf.zeros([1, *shape], dtype=specification.dtype)})
        if len(outputs) != 1:
            raise ValueError(f'Expected one WGS probability output, got {list(outputs)}')
        check_probabilities(next(iter(outputs.values())).numpy(), 1,
                            'Official WGS large model / TensorFlow', np)
        print('Model runtime checks passed on synthetic inputs; '
              'this does not measure variant-calling accuracy.', flush=True)


if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        print(f'Native DeepVariant runtime check FAILED: {error}', file=sys.stderr, flush=True)
        sys.exit(1)
