#!/usr/bin/env python3
"""Build the bundled, unmodified Beagle sources; no downloads or system writes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

SOURCE_SHA256 = '12521996021dbd79f8140e8adbb91c3f73bec51fd795a6594525bbe9fd486d23'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work-dir', type=Path, required=True,
                   help='Explicit writable build staging directory; never /tmp')
    p.add_argument('--output', type=Path, required=True,
                   help='New output JAR path; existing files are not overwritten')
    p.add_argument('--javac', default='javac', help='JDK 9+ compiler; uses --release 8')
    p.add_argument('--java', default='java')
    p.add_argument('--ecj-jar', type=Path,
                   help='Optional existing Eclipse compiler JAR instead of javac')
    args = p.parse_args()
    source = Path(__file__).resolve().parent / 'beagle.250227.zip'
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise SystemExit('Bundled source checksum mismatch')
    output = args.output.expanduser().resolve()
    if output.exists():
        raise SystemExit(f'Refusing to overwrite {output}')
    work_parent = args.work_dir.expanduser().resolve()
    if work_parent == Path('/tmp') or Path('/tmp') in work_parent.parents:
        raise SystemExit('Choose staging outside /tmp')
    work_parent.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='beagle_source_build_', dir=work_parent))
    temp = work / 'temporary'
    temp.mkdir()
    env = os.environ.copy()
    env.update(TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp))
    try:
        with zipfile.ZipFile(source) as z:
            for member in z.infolist():
                target = (work / member.filename).resolve()
                if not target.is_relative_to(work):
                    raise ValueError(f'Unsafe archive member: {member.filename}')
            z.extractall(work)
        classes = work / 'classes'
        classes.mkdir()
        files = sorted((work / 'src').rglob('*.java'))
        if not files:
            raise ValueError('No Java sources found')
        if args.ecj_jar:
            command = [args.java, f'-Djava.io.tmpdir={temp}', '-jar',
                       str(args.ecj_jar.resolve()), '-source', '8', '-target', '8', '-nowarn']
        else:
            command = [args.javac, f'-J-Djava.io.tmpdir={temp}', '--release', '8']
        command += ['-encoding', 'UTF-8', '-g', '-d', str(classes)]
        command += list(map(str, files))
        print(f'Compiling {len(files)} source files in {work}', flush=True)
        subprocess.run(command, check=True, env=env, cwd=work)
        temporary_jar = work / 'beagle.jar'
        entries = {'META-INF/MANIFEST.MF':
                   b'Manifest-Version: 1.0\r\nMain-Class: main.Main\r\n\r\n',
                   'gpl_license': (work / 'src/gpl_license').read_bytes()}
        entries.update({str(f.relative_to(classes)): f.read_bytes()
                        for f in classes.rglob('*.class')})
        with zipfile.ZipFile(temporary_jar, 'w', compression=zipfile.ZIP_DEFLATED,
                             compresslevel=9) as z:
            for name in sorted(entries):
                entry = zipfile.ZipInfo(name, date_time=(2025, 2, 27, 0, 0, 0))
                entry.compress_type = zipfile.ZIP_DEFLATED
                entry.external_attr = 0o100644 << 16
                z.writestr(entry, entries[name])
        result = subprocess.run([args.java, f'-Djava.io.tmpdir={temp}', '-jar',
                                 str(temporary_jar)], check=True, env=env,
                                capture_output=True, text=True)
        if 'beagle.27Feb25.75f.jar (version 5.5)' not in result.stdout + result.stderr:
            raise ValueError('Compiled program did not identify the expected release')
        with output.open('xb') as dest:
            dest.write(temporary_jar.read_bytes())
        digest = hashlib.sha256(output.read_bytes()).hexdigest()
        print(json.dumps({'output': str(output), 'sha256': digest,
                          'source_sha256': SOURCE_SHA256, 'java_target': 8}))
    except BaseException:
        print(f'Failed build diagnostics retained: {work}', flush=True)
        raise
    else:
        shutil.rmtree(work)


if __name__ == '__main__':
    main()
