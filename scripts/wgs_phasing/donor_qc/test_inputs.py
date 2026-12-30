"""Archive importer smoke tests using one synthetic donor and no filesystem data."""

import csv
import io
import json
import unittest
from zipfile import ZipFile

from .inputs import load_archives


def _archive(files):
    stream = io.BytesIO()
    with ZipFile(stream, "w") as target:
        for name, data in files.items():
            if name.endswith(".json"):
                target.writestr(name, json.dumps(data))
            else:
                tsv = io.StringIO()
                writer = csv.DictWriter(tsv, fieldnames=data[0], delimiter="\t")
                writer.writeheader()
                writer.writerows(data)
                target.writestr(name, tsv.getvalue())
    stream.seek(0)
    return stream


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        self.donor = dict(donor="001", species="human", sex="F", contigs="chr1,chrX",
                          selected_nuclear_contigs=2, vcf_records=6, phase_eligible_records=6,
                          phased_sites=4, phase_blocks=2, mean_autosomal_depth_x=30,
                          fraction_at_least_10=1, fraction_at_least_20=1)
        self.contigs = [
            dict(donor="001", species="human", chrom=chrom, verified=True,
                 records_sha256="a"*64, records=3*n, eligible=3*n, phased=2*n,
                 blocks=n, source_READ=2*n, source_UNPHASED=n)
            for chrom, n in (("chr1", 1), ("chrX", 1), ("total", 2))
        ]

    def baseline(self, copies=1):
        return _archive({"methods/donors.tsv": [self.donor]*copies,
                         "figures_and_tables/phase_continuity.tsv": self.contigs})

    def test_sex_chromosome_excluded_from_autosomal_totals(self):
        tables = load_archives(self.baseline())
        row, = tables["autosomal_panel"]
        self.assertEqual((row["donor"], row["records"], row["phased"]), ("001", 3, 2))
        self.assertEqual(tables["previous_nuclear"][0]["vcf_records"], 6)
        self.assertEqual(tables["paired_donors"], [])

    def test_duplicate_donor(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            load_archives(self.baseline(copies=2))

    def test_bad_phase_source_counts(self):
        self.contigs[0]["source_READ"] += 1
        with self.assertRaisesRegex(ValueError, "inconsistent phase counts"):
            load_archives(self.baseline())

    def test_incomplete_or_unrelated_update(self):
        stale = dict(donor="001", chrom="chr1", passed=True, native_autosomes=["chr1"],
                     old_records_sha256="b"*64)
        for audits, error in [({}, "chromosome audits"),
                              ({"audit__001__chr1": stale}, "SHA256 mismatch")]:
            with self.subTest(error=error):
                update = _archive({"final.json": {"passed": True, "donors": {"001": {}}},
                                   "audit.json": audits})
                with self.assertRaisesRegex(ValueError, error):
                    load_archives(self.baseline(), update=update)

    def test_dv40_receipt_from_another_run(self):
        key = "audit__001__chr1"
        summary = dict(unit="summary__001", parents={key: "expected"},
                       data=dict(donor="001", whole_autosomes={}, pass_qc=True, status="TEST"))
        update = _archive({"units/summary__001.json": summary,
                           f"units/{key}.json": {"unit": key, "id": "different"}})
        with self.assertRaisesRegex(ValueError, "audit receipt ID mismatch"):
            load_archives(self.baseline(), update=update)
