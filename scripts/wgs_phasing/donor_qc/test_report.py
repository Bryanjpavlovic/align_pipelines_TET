"""Run the installed plotting command against small synthetic input archives."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from zipfile import ZipFile

from . import test_inputs
from .paired import _headline

ENTRY = Path(__file__).resolve().parents[1] / 'plot_donor_qc.py'


class ReportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        fixture = test_inputs.ArchiveTests()
        fixture.setUp()
        self.fixture = fixture
        self.input = self.root / 'validation.zip'
        self.input.write_bytes(fixture.baseline().getvalue())

    def render(self, *args, code=0):
        result = subprocess.run([sys.executable, '-I', '-B', str(ENTRY), '--no-png', '--date',
                                 '2001-01-01', *args], cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, code, result.stdout + result.stderr)
        return result

    def test_baseline_and_replay(self):
        self.render('--validation', self.input, '--out', 'one')
        stats = json.loads((self.root / 'one/run.json').read_text())
        self.assertEqual((stats['donor_count'], stats['phased_sites'], stats['eligible_sites']), (1,2,3))
        self.assertEqual(stats['status'], 'REFERENCE')
        self.assertNotIn('phased_counts', stats['pages'])
        name = 'Tet_Donor_QC_Original'
        path = self.root / 'one' / (name + '.zip')
        with ZipFile(path) as z:
            self.assertIsNone(z.testzip())
            self.assertEqual(sum(k.startswith('vector/') for k in z.namelist()), len(stats['pages']))
        self.render('--tables', path, '--out', 'two')
        def pdf(folder):
            return (self.root / folder / (name+'.pdf')).read_bytes()
        self.assertTrue(pdf('one').startswith(b'%PDF'))
        self.assertEqual(pdf('one'), pdf('two'))

    def test_zero_eligible(self):
        self.fixture.donor['phase_eligible_records'] = 0
        self.fixture.donor['phased_sites'] = self.fixture.donor['phase_blocks'] = 0
        for r in self.fixture.contigs:
            r.update(eligible=0, phased=0, blocks=0, source_READ=0, source_UNPHASED=0, source_INELIGIBLE=r['records'])
        self.input.write_bytes(self.fixture.baseline().getvalue())
        self.render('--validation', self.input, '--out', 'zero')

    def test_protect_output(self):
        sentinel = self.root / 'existing'
        sentinel.mkdir()
        (sentinel / 'keep').write_text('original')
        result = self.render('--validation', self.input, '--out', sentinel, code=1)
        self.assertIn('already exists', result.stderr)
        self.assertEqual((sentinel / 'keep').read_text(), 'original')

    def test_incomplete_update_publishes_nothing(self):
        result = self.render('--validation', self.input, '--update', self.input, '--out', 'invalid', code=1)
        self.assertIn('STOP', result.stderr)
        self.assertFalse((self.root / 'invalid').exists())

    def test_negative_and_tied_changes(self):
        self.assertIn('fell', _headline('Sites', 3, 2))
        self.assertIn('held', _headline('Sites', 3, 3))
