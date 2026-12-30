#!/usr/bin/env python3
"""Prepare and package the native DeepVariant 1.10.0 source build.

Only the explicitly supplied staging/output directories are written. Compilation,
shared installation, module creation and cleanup are owned by the calling setup
script. This helper never executes upstream prerequisite/install scripts.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path, PurePosixPath
import posixpath
import re
import shutil
import stat
import subprocess
import tarfile
import tempfile
import urllib.request
import zipfile

ABSL = '29bf8085f3bf17b84d30e34b3d7ff8248fda404e'
PYBIND = 'a7b91e33269ab6f3f90167291af2c4179fc878f5'
SOURCES = (
    ('deepvariant', 'deepvariant-1.10.0', 'deepvariant-v1.10.0.tar.gz',
     'https://codeload.github.com/google/deepvariant/tar.gz/refs/tags/v1.10.0'),
    ('tensorflow', 'tensorflow-2.16.1', 'tensorflow-v2.16.1.tar.gz',
     'https://codeload.github.com/tensorflow/tensorflow/tar.gz/refs/tags/v2.16.1'),
    ('abseil', 'abseil-cpp-' + ABSL, 'abseil-' + ABSL + '.tar.gz',
     'https://codeload.github.com/abseil/abseil-cpp/tar.gz/' + ABSL),
)
PROGRAMS = ('make_examples', 'call_variants', 'postprocess_variants')
MODEL_BASE = 'https://storage.googleapis.com/deepvariant/models/DeepVariant/1.10.0/'
MODEL_FILES = (
    ('wgs/fingerprint.pb', 'savedmodels/deepvariant.wgs.savedmodel/fingerprint.pb'),
    ('wgs/saved_model.pb', 'savedmodels/deepvariant.wgs.savedmodel/saved_model.pb'),
    ('wgs/model.example_info.json', 'savedmodels/deepvariant.wgs.savedmodel/model.example_info.json'),
    ('wgs/variables/variables.data-00000-of-00001',
     'savedmodels/deepvariant.wgs.savedmodel/variables/variables.data-00000-of-00001'),
    ('wgs/variables/variables.index', 'savedmodels/deepvariant.wgs.savedmodel/variables/variables.index'),
    ('wgs_small/model.keras', 'smallmodels/deepvariant.wgs.smallmodel/model.keras'),
)


def absolute(value: str) -> Path:
    path = Path(value)
    if not path.is_absolute():
        raise ValueError(f'Absolute path required: {value}')
    return path.resolve()


def require_file(path: Path) -> Path:
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Required nonempty file missing: {path}')
    return path


def download(url: str, target: Path) -> Path:
    """Reuse completed downloads; incomplete files remain in owned staging."""
    if target.is_file() and target.stat().st_size:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + '.partial')
    print(f'Download {url} -> {target}', flush=True)
    # Source/model downloads are not the expensive compile boundary. Restart an
    # interrupted transfer rather than trusting incomplete bytes as a product.
    request = urllib.request.Request(url, headers={'User-Agent': 'phasing-native-setup/1.0'})
    with urllib.request.urlopen(request, timeout=120) as response, partial.open('wb') as handle:
        shutil.copyfileobj(response, handle, length=1024 * 1024)
    require_file(partial).replace(target)
    return target


def relative_member(name: str) -> PurePosixPath:
    path = PurePosixPath(name)
    if path.is_absolute() or '..' in path.parts or '\\' in name:
        raise ValueError(f'Unsafe archive member: {name!r}')
    return path


def extract_source(archive: Path, expected_root: str, destination: Path, temporary: Path):
    if destination.is_dir():
        print(f'Reuse source directory: {destination}', flush=True)
        return
    if destination.exists():
        raise ValueError(f'Source destination is not a directory: {destination}')
    with tempfile.TemporaryDirectory(prefix='extract-source.', dir=temporary) as work:
        work = Path(work)
        with tarfile.open(archive, 'r:gz') as source:
            for member in source.getmembers():
                path = relative_member(member.name)
                if not path.parts or path.parts[0] != expected_root:
                    raise ValueError(f'Unexpected source archive root: {member.name}')
                if not (member.isfile() or member.isdir() or member.issym() or member.islnk()):
                    raise ValueError(f'Unsupported source archive member: {member.name}')
                if member.issym() or member.islnk():
                    link = PurePosixPath(member.linkname)
                    if link.is_absolute():
                        raise ValueError(f'Absolute archive link: {member.name}')
                    base = path.parent if member.issym() else PurePosixPath('.')
                    resolved = PurePosixPath(posixpath.normpath(str(base / link)))
                    if not resolved.parts or resolved.parts[0] != expected_root or '..' in resolved.parts:
                        raise ValueError(f'Escaping source archive link: {member.name}')
                target = work / path
                if not target.resolve().is_relative_to(work):
                    raise ValueError(f'Escaping source extraction: {member.name}')
                # All names/link targets are bounded above; retain executable
                # source script modes but never extract device/fifo entries.
                extract_options = {'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}
                source.extract(member, work, set_attrs=True, numeric_owner=False, **extract_options)
        destination.parent.mkdir(parents=True, exist_ok=True)
        (work / expected_root).replace(destination)


def replace_once_or_present(path: Path, old: str, new: str):
    text = path.read_text()
    if old not in text and new in text:
        return
    if text.count(old) != 1:
        raise ValueError(f'Expected exactly one upstream substitution in {path}: {old!r}')
    path.write_text(text.replace(old, new, 1))


def prepare(args):
    source_root, downloads, temporary = map(absolute, (args.source_root, args.download_dir, args.tmp_dir))
    python = require_file(absolute(args.python))
    if not os.access(python, os.X_OK):
        raise ValueError(f'Python is not executable: {python}')
    for path in (source_root, downloads, temporary):
        path.mkdir(parents=True, exist_ok=True)
    for directory, archive_root, filename, url in SOURCES:
        archive = download(url, downloads / filename)
        extract_source(archive, archive_root, source_root / directory, temporary)
    dv, tf = source_root / 'deepvariant', source_root / 'tensorflow'
    patch = require_file(dv / 'third_party/tensorflow.bzl.patch')
    target = require_file(tf / 'tensorflow/tensorflow.bzl')
    trial = subprocess.run(['patch', '--batch', '--forward', '--dry-run', str(target), str(patch)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if trial.returncode == 0:
        subprocess.run(['patch', '--batch', '--forward', str(target), str(patch)], check=True)
    else:
        applied = subprocess.run(['patch', '--batch', '--reverse', '--dry-run', str(target), str(patch)],
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if applied.returncode:
            raise ValueError('Official TensorFlow patch cannot be applied or recognized:\n' + trial.stdout)
    workspace2 = tf / 'tensorflow/workspace2.bzl'
    for old, new in (
        ('v2.10.4.tar.gz', PYBIND + '.zip'),
        ('832e2f309c57da9c1e6d4542dedd34b24e4192ecb4d62f6f4866a737454c9970',
         '09d2ab67e91457c966eb335b361bdc4d27ece2d4dea681d22e5d8307e0e0c023'),
        ('pybind11-2.10.4', 'pybind11-' + PYBIND),
    ):
        replace_once_or_present(workspace2, old, new)
    build = dv / 'BUILD'
    text, count = re.subn(r'("@bazel_tools//tools/python:PY3":\s*)"[^"\n]*"',
                          lambda match: match[1] + json.dumps(str(python)), build.read_text())
    if count != 1:
        raise ValueError('Expected one explicit DeepVariant Bazel Python runtime')
    build.write_text(text)
    # This legacy target is unreferenced by the three selected programs. Keep
    # its repository rooted inside owned staging instead of unrelated /usr/local.
    clif = absolute(args.clif_root) if args.clif_root else source_root / 'clif_empty'
    clif.mkdir(parents=True, exist_ok=True)
    workspace = dv / 'WORKSPACE'
    text, count = re.subn(r'(name = "clif",\s*build_file = "third_party/clif.BUILD",\s*path = )"[^"\n]*"',
                          lambda match: match[1] + json.dumps(str(clif)), workspace.read_text())
    if count != 1:
        raise ValueError('Expected one legacy CLIF local repository declaration')
    workspace.write_text(text)
    print('Prepared DeepVariant 1.10.0, TensorFlow 2.16.1, matching Abseil and official patches.', flush=True)


def extract_program(archive: Path, program: str, libexec: Path, temporary: Path):
    """Retain the Bazel launcher/import logic, with pre-extracted runfiles."""
    with tempfile.TemporaryDirectory(prefix=f'package-{program}.', dir=temporary) as work:
        work = Path(work)
        with zipfile.ZipFile(require_file(archive)) as source:
            launcher = source.read('__main__.py').decode()
            launcher, count = re.subn(r'(def IsRunningFromZip\(\):\s*\n\s*)return True',
                                       r'\1return False', launcher)
            if count != 1:
                raise ValueError(f'Unrecognized Bazel ZIP launcher in {archive}')
            launcher, count = re.subn(r'^PYTHON_BINARY = [^\n]+$', 'PYTHON_BINARY = sys.executable',
                                       launcher, count=1, flags=re.M)
            if count != 1:
                raise ValueError(f'Cannot relocate interpreter in {archive}')
            deferred_links = []
            for member in source.infolist():
                path = relative_member(member.filename)
                if path == PurePosixPath('__main__.py'):
                    continue
                if path == PurePosixPath('__init__.py') and member.file_size == 0:
                    continue
                if not path.parts or path.parts[0] != 'runfiles':
                    raise ValueError(f'Unexpected Bazel ZIP member: {member.filename}')
                target = work / path
                mode = member.external_attr >> 16
                if member.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                # This is the same monolithic-extension link repair made by the
                # official fix_zip_file. The streaming TensorFlow op is distinct.
                if (len(path.parts) > 1 and path.parts[1] == 'com_google_deepvariant'
                        and target.suffix == '.so' and target.name != 'examples_from_stream.so'):
                    common = work / 'runfiles/com_google_protobuf/python/google/protobuf/pyext/_message.so'
                    deferred_links.append((target, os.path.relpath(common, target.parent)))
                    continue
                if stat.S_ISLNK(mode):
                    link = source.read(member).decode()
                    if Path(link).is_absolute() or not (target.parent / link).resolve().is_relative_to(work):
                        raise ValueError(f'Escaping ZIP symlink: {member.filename}')
                    deferred_links.append((target, link))
                    continue
                with source.open(member) as reader, target.open('wb') as writer:
                    shutil.copyfileobj(reader, writer, length=1024 * 1024)
                target.chmod((mode & 0o777) or 0o644)
            common = require_file(work / 'runfiles/com_google_protobuf/python/google/protobuf/pyext/_message.so')
            for target, link in deferred_links:
                target.symlink_to(link)
                if not target.is_file():
                    raise ValueError(f'Packaged extension link is unresolved: {target}')
        libexec.mkdir(parents=True, exist_ok=True)
        output = libexec / (program + '.runfiles')
        if output.is_symlink() or (output.exists() and not output.is_dir()):
            raise ValueError(f'Refusing unexpected package output: {output}')
        if output.exists():
            shutil.rmtree(output)
        (work / 'runfiles').replace(output)
        stub = libexec / program
        stub.write_text(launcher)
        stub.chmod(0o755)
    print(f'Packaged {program}: extracted native runfiles and relocatable Python launcher', flush=True)


def remove_build_rpaths(app: Path, build_root: Path, patchelf: Path):
    """Keep relative loader paths; remove absolute references to disposable work."""
    require_file(patchelf)
    if not os.access(patchelf, os.X_OK):
        raise ValueError(f'patchelf is not executable: {patchelf}')
    seen = set()
    for entry in sorted((app / 'libexec').rglob('*.so')):
        binary = entry.resolve()
        if binary in seen:
            continue
        seen.add(binary)
        if not binary.is_relative_to(app):
            raise ValueError(f'Native library escaped application package: {entry}')
        old = subprocess.check_output([str(patchelf), '--print-rpath', str(binary)], text=True).strip()
        paths = old.split(':') if old else []
        kept = [path for path in paths
                if not (Path(path).is_absolute() and Path(path).resolve().is_relative_to(build_root))]
        if kept != paths:
            command = ([str(patchelf), '--set-rpath', ':'.join(kept), str(binary)] if kept else
                       [str(patchelf), '--remove-rpath', str(binary)])
            subprocess.run(command, check=True)
            print(f'Removed build-directory loader paths: {binary}', flush=True)


def package(args):
    source_root, app, temporary = map(absolute, (args.source_root, args.app_dir, args.tmp_dir))
    temporary.mkdir(parents=True, exist_ok=True)
    dv = source_root / 'deepvariant'
    for program in PROGRAMS:
        extract_program(dv / 'bazel-bin' / 'deepvariant' / (program + '.zip'),
                        program, app / 'libexec', temporary)
    shutil.copyfile(require_file(dv / 'scripts/run_deepvariant.py'), app / 'libexec/run_deepvariant.py')
    shutil.copyfile(require_file(dv / 'bazel-bin/licenses.zip'), app / 'licenses.zip')
    shutil.copyfile(require_file(dv / 'LICENSE'), app / 'LICENSE')
    remove_build_rpaths(app, source_root.parent, absolute(args.patchelf))


def models(args):
    app, downloads = map(absolute, (args.app_dir, args.download_dir))
    for destination, remote in MODEL_FILES:
        source = download(MODEL_BASE + remote, downloads / 'models' / destination)
        target = app / 'models' / destination
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    meta = json.loads(require_file(app / 'models/wgs/model.example_info.json').read_text())
    if meta.get('version') != '1.10.0':
        raise ValueError('Downloaded WGS model metadata does not identify version 1.10.0')
    print('Prepared official DeepVariant 1.10.0 WGS SavedModel and WGS small model.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    p = commands.add_parser('prepare')
    p.add_argument('--source-root', required=True)
    p.add_argument('--download-dir', required=True)
    p.add_argument('--tmp-dir', required=True)
    p.add_argument('--python', required=True)
    p.add_argument('--clif-root')
    p.set_defaults(function=prepare)
    p = commands.add_parser('package')
    p.add_argument('--source-root', required=True)
    p.add_argument('--app-dir', required=True)
    p.add_argument('--tmp-dir', required=True)
    p.add_argument('--patchelf', required=True)
    p.set_defaults(function=package)
    p = commands.add_parser('models')
    p.add_argument('--app-dir', required=True)
    p.add_argument('--download-dir', required=True)
    p.set_defaults(function=models)
    args = parser.parse_args()
    try:
        args.function(args)
    except (ValueError, OSError, subprocess.CalledProcessError, tarfile.TarError, zipfile.BadZipFile) as error:
        parser.exit(2, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
