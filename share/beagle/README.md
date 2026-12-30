# Beagle 5.5 — 27Feb25.75f

This directory contains the unchanged official Java program, matching complete
source archive, GPL license, checksums, and an optional local source-build recipe.
The pipeline uses the packaged JAR directly; jobs do not install or download Java
software. Java must already be available in the loaded software environment.

Official release: https://faculty.washington.edu/browning/beagle/beagle.html

| File | Purpose |
| --- | --- |
| `beagle.27Feb25.75f.jar` | Exact upstream executable; Beagle 5.5 |
| `beagle.250227.zip` | Matching upstream source, 135 Java files |
| `gpl_license` | GPLv3 text; upstream distributes Beagle as GPLv3 or later |
| `PROVENANCE.json` | URLs, hashes, and observed validation |
| `build_beagle.py` | Offline source compilation with an existing JDK |
| `SHA256SUMS` | Checksums of these distributed files |

The complete source archive preserves upstream copyright and license notices.
Beagle has no warranty; see `gpl_license`. For published genotype-phasing analyses,
cite Browning BL, Tian X, Zhou Y, Browning SR (2021),
https://doi.org/10.1016/j.ajhg.2021.08.005, and report this exact release.

## Verification

From this directory, run `sha256sum --check SHA256SUMS`.
Upstream requires Java 8 or newer; the supplied program was exercised on
OpenJDK 21.0.13. The local test used 10 public chimpanzee reference individuals
and one held-out target over 1,320 matched sites. It completed, and the official
and independently compiled programs produced identical variant records with
the same random seed and one thread. This checks execution and rebuild
consistency; it is not a genome-wide phasing-accuracy benchmark.

## Optional source compilation

Use a JDK with `javac` (JDK 9+ for `--release 8`), and Python from the existing
module/conda environment. This command requires an explicit staging directory
and new output filename; substitute locations within your own setup area:

```bash
python build_beagle.py \
    --work-dir "$PWD/build_work" \
    --output "$PWD/beagle.27Feb25.75f.local.jar"
```

`--javac /path/to/jdk/bin/javac` and `--java /path/to/jdk/bin/java` select an
existing JDK explicitly. Compilation performs no downloads. Temporary files
remain under the chosen staging directory; owned work is removed on success
and retained on failure. The output archive uses sorted entries and fixed
timestamps, making repeat builds deterministic with the same compiler.
Different compilers can generate different bytecode, so a local build is not
expected to have the official JAR's SHA256.

An optional `--ecj-jar /path/to/existing/ecj.jar` supports Eclipse ECJ. We tested
ECJ 3.38.0 with Java 8 source/bytecode targets on Java 21 because the validation
environment had a JRE but no `javac`. That path checks Java 8 language and
bytecode levels, not Java 8 API compatibility. The compiler itself is not
bundled or required for routine pipeline execution.
