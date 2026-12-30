"""Snapshot the caller and its pinned dependencies on shared storage before submission."""
import hashlib
from pathlib import Path

RELEASE = 'dd03ea8f6a32b1782d4f859def6bd34d70e658f923a6f52f16cce4138601f12b'
DEPLOYED = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/deployments/wgs_phasing')
FROZEN = (
    'population_support/beagle/PROVENANCE.json',
    'population_support/beagle/beagle.27Feb25.75f.jar',
    'population_support/beagle/gpl_license',
    'population_support/panel_registry.json',
    'population_support/phase_helpers.py',
    'population_support/records.py',
    'production_aux.py',
    'production_native.py',
    'production_population.py',
    'wgs_phasing/cohort_call_variants.py',
    'wgs_phasing/cohort_gather_native_phase.py',
    'wgs_phasing/cohort_phase_variants.py',
    'wgs_phasing/cohort_qc.py',
    'wgs_phasing/cohort_reference_config.json',
    'wgs_phasing/core/aggregate.py',
    'wgs_phasing/core/blocks.py',
    'wgs_phasing/core/delivery_overlap.py',
    'wgs_phasing/core/evaluate.py',
    'wgs_phasing/core/family.py',
    'wgs_phasing/core/optional.py',
    'wgs_phasing/core/records.py',
)
REPLACEMENTS = ('population_support/phase_helpers.py', 'wgs_phasing/cohort_phase_variants.py')
SIGNATURE = {
    'gatk': '96b99f1a22e114edfdd108d22efe5b2c21a456388d2ebc70197d4db44cfcf4ce',
    'dv40': 'dcf7347d38064a0afc6b59f1fc89fad185d76fb10bed114e9bdac28252342d66',
}
OWN = {
    'gatk': 'aux_prod.py compose_prod.py gatk_call.py phase_prod.py live_check.py original_caller.ref roster.json'.split(),
    'dv40': 'dvcall.py dvphase.py dvqc.py roster.json'.split(),
}
SHARED = 'final_qc.py final_truth.py verify_prod.py phase_bindings.json qc_windows.json'.split()
BENCH = (
    'callers.py',
    'centromeres.py',
    'cmp_alleles.py',
    'cohort_call_variants.py',
    'hc.py',
    'panel.py',
    'plot.py',
    'previous.py',
    'report.py',
    'screen.py',
    'study.py',
    'templates.py',
    'truth.py',
)


def _release(root, mode):
    names = set(FROZEN)
    if mode == 'gatk':
        names.difference_update(REPLACEMENTS)
    else:
        names.remove('production_aux.py')
    for base in (root / 'releases', DEPLOYED):
        folder = base / RELEASE / 'code'
        try:
            files = {name: (folder / name).read_bytes() for name in sorted(names)}
        except FileNotFoundError:
            continue
        check = hashlib.sha256()
        for name, raw in files.items():
            check.update(name.encode() + b'\0' + hashlib.sha256(raw).digest())
        if check.hexdigest() != SIGNATURE[mode]:
            raise ValueError(f'Unexpected release contents under {folder}')
        return files
    raise FileNotFoundError(f'Required release {RELEASE} missing or incomplete in {root / "releases"} and {DEPLOYED}')


def stage(src, dest, mode):
    root = src.parent
    frozen = _release(root, mode)
    frozen['wgs_phasing/cohort_compose_phase.py'] = (root / 'shared/cohort_compose_phase.py').read_bytes()
    if mode == 'gatk':
        for name in REPLACEMENTS:
            frozen[name] = (src / Path(name).name).read_bytes()
    files = {'legacy/' + name: raw for name, raw in frozen.items()}
    files.update({name: (src / name).read_bytes() for name in OWN[mode]})
    files.update({name: (root / 'shared' / name).read_bytes() for name in SHARED})
    files.update({'bench/' + name: (root / 'one_rule' / name).read_bytes() for name in BENCH})
    files['bench/__init__.py'] = b''
    files['driver.py'] = (src / '__main__.py').read_bytes()
    dest.mkdir()
    for name, raw in files.items():
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as stream:
            stream.write(raw)
