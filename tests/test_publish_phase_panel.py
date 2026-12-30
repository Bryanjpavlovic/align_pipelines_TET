"""Small real VCF to BCF round trips, with the two conflicting caller headers."""

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "wgs_phasing"))
import publish_phase_panel as export

try:
    import pysam
    import pysam.bcftools
except ImportError:
    pysam = None


class FormatFields(unittest.TestCase):
    def test_haploid_or_unphased_rows_can_lack_phase_annotations(self):
        self.assertEqual(export.phase("chrX\tGT:DP\t1:22"), ("1", ".", "."))
        self.assertEqual(export.phase("chr1\tGT:PS\t0/1"), ("0/1", ".", "."))
        self.assertEqual(export.phase("chr1\tGT:PHS\t0/1:UNPHASED"), ("0/1", ".", "UNPHASED"))
        with self.assertRaises(ValueError):
            export.phase("chr1\tDP\t22")


class Preliminary(unittest.TestCase):
    def setUp(self):
        source = Path(export.__file__).parent / "cohort" / "final" / "preliminary_40x.json"
        self.data = json.loads(source.read_bytes())
        self.final = dict(schema="tet_native_bcf_v1", donors={})
        for d, spec in self.data["donors"].items():
            contigs = {c: dict(origin="final_panel_autosomal") for c in spec["contigs"]}
            contigs["CM054457.2"] = dict(origin="production")
            self.final["donors"][d] = dict(
                species="chimp",
                action=export.REBUILT,
                reference=spec["reference"],
                contigs=contigs,
                reference_manifest="ref.json",
                reference_manifest_sha256="abc",
            )

    def test_only_three_audited_autosomal_sets(self):
        comp = export.comparison_panel(self.data, self.final)
        self.assertEqual(sorted(comp["donors"]), ["C3649", "C40280", "C8861"])
        total = 0
        for d, spec in comp["donors"].items():
            routes = export.groups(spec)["dv40.autosomes"]
            self.assertEqual(len(routes), 23)
            self.assertNotIn("CM054457.2", routes)
            self.assertIn("CM068905.1", routes)
            self.assertIn("CM068906.1", routes)
            for r in routes.values():
                self.assertIn("/temp_dv40_20261217/staged/gather/" + d + "/", r["vcf"])
                self.assertEqual(r["csi"], r["vcf"] + ".csi")
                self.assertRegex(r["records_sha256"], "^[0-9a-f]{64}$")
                total += r["records"]
        self.assertEqual(total, 26149413)

    def test_reject_changed_donor_or_reference(self):
        self.final["donors"]["C8861"]["reference"] = "other.fa"
        with self.assertRaisesRegex(ValueError, "dictionary"):
            export.comparison_panel(self.data, self.final)
        self.data["donors"].pop("C40280")
        with self.assertRaisesRegex(ValueError, "comparison set"):
            export.comparison_panel(self.data, self.final)

    def test_reject_changed_record_count(self):
        self.data["donors"]["C3649"]["contigs"]["CM054434.2"]["records"] -= 1
        with self.assertRaisesRegex(ValueError, "counts"):
            export.comparison_panel(self.data, self.final)


class Scheduling(unittest.TestCase):
    def test_status_does_not_create_work_and_suspended_job_blocks_relaunch(self):
        with tempfile.TemporaryDirectory() as path:
            root = Path(path)
            dest = root / "release"
            args = ["--source", path, "--destination", str(dest)]
            with patch.object(sys, "argv", ["publish", "status", *args]):
                export.main()
            self.assertFalse(list(root.iterdir()))
            (root / "panel_manifest.json").write_text('{"donors": {"H1": {}}}')
            with patch.object(sys, "argv", ["publish", "launch", *args]), patch.object(
                export, "read_panel", return_value={"donors": {"H1": {}}}
            ), patch.dict(os.environ, SBATCH_NODELIST="char", SQUEUE_STATES="RUNNING"), patch.object(
                subprocess, "check_output", return_value="52 SUSPENDED pika"
            ) as run:
                export.main()
            run.assert_called_once()
            self.assertIn("SUSPENDED", " ".join(run.call_args.args[0]))
            self.assertNotIn("SBATCH_NODELIST", run.call_args.kwargs["env"])
            self.assertNotIn("SQUEUE_STATES", run.call_args.kwargs["env"])


@unittest.skipUnless(pysam, "requires pysam with bcftools")
class Publish(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        (self.work / "pending" / "bcf").mkdir(parents=True)
        (self.work / "pending" / export.ARCHIVE).write_bytes(b"fixture")
        self.dest = self.work / "published"
        ref = self.work / "reference.fa"
        ref.write_text(">chr1\nACGT\n>chrX\nACGT\n")
        pysam.faidx(str(ref))
        self.current = self.vcf("final_panel_autosomal", {"chr1": "1|0:2:READ:2.75"})
        self.old = self.vcf("production", {"chr1": "0|1:2:FAMILY:12", "chrX": "1:.:INELIGIBLE:9"})
        self.spec = dict(
            action=export.REBUILT,
            species="human",
            reference=str(ref),
            contigs={"chr1": self.current["chr1"], "chrX": self.old["chrX"]},
        )
        native = self.work / "reference.json"
        native.write_text(
            json.dumps(
                dict(
                    assembly="fixture",
                    lengths={"chr1": 4, "chrX": 4},
                    sequence_sha256={"chr1": hashlib.sha256(b"ACGT").hexdigest()},
                )
            )
        )
        self.spec["source_map"] = dict(
            sample="H1",
            reference=str(ref),
            reference_manifest=str(native),
            reference_manifest_sha256=export.checksum(native),
            nuclear_order=["chr1", "chrX"],
            contigs=self.spec["contigs"],
        )
        self.panel = dict(donors={"H1": self.spec}, algorithm="test", scope="nuclear", accuracy="test")

    def vcf(self, origin, fields):
        path = self.work / (origin + ".vcf.gz")
        kind = "Integer" if origin == "production" else "Float"
        header = f"""##fileformat=VCFv4.2
##contig=<ID=chr1,length=4>
##contig=<ID=chrX>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##FORMAT=<ID=PHS,Number=1,Type=String,Description="Source">
##FORMAT=<ID=XX,Number=1,Type={kind},Description="Other">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tH1
"""
        routes = {}
        with pysam.BGZFile(str(path), "wb") as f:
            f.write(header.encode())
            for c, value in fields.items():
                row = f"{c}\t2\t.\tC\tA\t90.00\tPASS\t.\tGT:PS:PHS:XX\t{value}\n".encode()
                f.write(row)
                routes[c] = dict(
                    origin=origin,
                    vcf=str(path),
                    csi=str(path) + ".csi",
                    records=1,
                    records_sha256=hashlib.sha256(row).hexdigest(),
                )
        pysam.tabix_index(str(path), preset="vcf", csi=True)
        return routes

    def test_separate_headers_no_stale_autosomes(self):
        export.convert(self.work, "H1", self.spec)
        self.assertTrue(export.completed(self.work, "H1"))
        export.publish(self.work, self.dest, self.panel)
        m = json.loads((self.dest / "manifest.json").read_text())
        routes = m["donors"]["H1"]["contigs"]
        with pysam.VariantFile(str(self.dest / routes["chr1"]["bcf"])) as bcf:
            (record,) = bcf.fetch("chr1")
            self.assertEqual(dict(record.samples["H1"]), dict(GT=(1, 0), PS=2, PHS="READ", XX=2.75))
            self.assertTrue(record.samples["H1"].phased)
        with pysam.VariantFile(str(self.dest / routes["chrX"]["bcf"])) as bcf:
            self.assertEqual([r.contig for r in bcf], ["chrX"])
            self.assertEqual(next(bcf.fetch("chrX")).samples["H1"]["GT"], (1,))
        subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=self.dest, check=True)

    def test_carry_and_do_not_overwrite(self):
        self.spec.update(action="carry_unchanged_user_excluded", contigs=self.old)
        self.spec["source_map"]["contigs"] = self.old
        export.convert(self.work, "H1", self.spec)
        self.assertTrue((self.work / "pending/bcf/H1.nuclear.bcf.csi").exists())
        self.dest.mkdir()
        with self.assertRaisesRegex(ValueError, "already exists"):
            export.publish(self.work, self.dest, self.panel)

    def test_bad_source_cannot_publish(self):
        self.spec["contigs"]["chrX"]["records_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "Source differs"):
            export.convert(self.work, "H1", self.spec)
        self.assertFalse(export.completed(self.work, "H1"))
        self.assertFalse(self.dest.exists())

    def test_bad_reference_cannot_publish(self):
        export.convert(self.work, "H1", self.spec)
        Path(self.spec["reference"]).write_text(">chr1\nACCC\n>chrX\nACGT\n")
        with self.assertRaisesRegex(ValueError, "Reference changed"):
            export.publish(self.work, self.dest, self.panel)
        self.assertFalse(self.dest.exists())


if __name__ == "__main__":
    unittest.main()
