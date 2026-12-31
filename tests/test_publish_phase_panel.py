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
        self.final = dict(schema="tet_native_bcf_v2", donors={})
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

    def vcf(self, origin, fields, phs_number="1"):
        path = self.work / (origin + ".vcf.gz")
        kind = "Integer" if origin == "production" else "Float"
        header = f"""##fileformat=VCFv4.2
##contig=<ID=chrX>
##contig=<ID=chr1,length=4>
##contig=<ID=chrM,length=3>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set in {origin}">
##FORMAT=<ID=PHS,Number={phs_number},Type=String,Description="Source in {origin}">
##INFO=<ID=XX,Number=1,Type={kind},Description="Information">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Genotype likelihoods">
##FILTER=<ID=Test,Description="Filter from {origin}">
##INFO=<ID=NOTE,Number=1,Type=String,Description="Free text">
##FORMAT=<ID=XX,Number=1,Type={kind},Description="Other">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tH1
"""
        routes = {}
        with pysam.BGZFile(str(path), "wb") as f:
            f.write(header.encode())
            for c in ("chrX", "chr1"):
                if c not in fields:
                    continue
                value = fields[c]
                row = f"{c}\t2\t.\tC\tA\t90.00\tPASS\t.\tGT:PS:PHS:XX\t{value}\n".encode()
                if c == "chrX":
                    row += b"chrX\t3\tXX\tG\tT,GA\t.\tTest\tXX=13;NOTE=XX\tGT:PS:PHS:XX:PL\t2|1:2:READ:8:90,80,70,60,0,40\n"
                    row += b"chrX\t3\t.\tG\tA\t.\t.\t.\tGT:PS:PHS\t.|1:2:READ\n"
                    row += b"chrX\t4\t.\tT\tC\t.\tPASS\t.\tGT:PS:PHS\t0/1:.:UNPHASED\n"
                f.write(row)
                routes[c] = dict(
                    origin=origin,
                    vcf=str(path),
                    csi=str(path) + ".csi",
                    records=row.count(b"\n"),
                    records_sha256=hashlib.sha256(row).hexdigest(),
                )
        pysam.tabix_index(str(path), preset="vcf", csi=True, force=True)
        return routes

    def test_one_indexed_file_no_stale_autosomes(self):
        export.convert(self.work, "H1", self.spec)
        self.assertTrue(export.completed(self.work, "H1"))
        export.publish(self.work, self.dest, self.panel)
        m = json.loads((self.dest / "manifest.json").read_text())
        self.assertEqual(m["schema"], "tet_native_bcf_v2")
        donor = m["donors"]["H1"]
        routes = donor["contigs"]
        self.assertEqual(set(donor["files"]), {"bcf/H1.nuclear.bcf", "bcf/H1.nuclear.bcf.csi"})
        self.assertEqual(routes["chr1"]["bcf"], routes["chrX"]["bcf"])
        self.assertEqual([routes[c]["role"] for c in ("chr1", "chrX")], ["autosomes", "sex"])
        self.assertEqual(
            donor["field_aliases"]["production"],
            {"FORMAT": {"XX": "PROD_XX_2"}, "INFO": {"XX": "PROD_XX"}, "FILTER": {"Test": "PROD_Test"}},
        )
        for name in ("production", "final_panel_autosomal"):
            self.assertIn("Source in " + name, "\n".join(donor["source_headers"][name]))
        with pysam.VariantFile(str(self.dest / routes["chr1"]["bcf"])) as bcf:
            (record,) = bcf.fetch("chr1")
            self.assertEqual(dict(record.samples["H1"]), dict(GT=(1, 0), PS=2, PHS="READ", XX=2.75))
            self.assertTrue(record.samples["H1"].phased)
            self.assertEqual(list(bcf.header.contigs), ["chr1", "chrX"])
            hap, multi, partial, unphased = bcf.fetch("chrX")
            self.assertEqual(dict(hap.samples[0]), dict(GT=(1,), PS=None, PHS="INELIGIBLE", PROD_XX_2=9))
            self.assertEqual(multi.id, "XX")
            self.assertEqual(multi.alleles, ("G", "T", "GA"))
            self.assertEqual(list(multi.filter), ["PROD_Test"])
            self.assertEqual(dict(multi.info), dict(PROD_XX=13, NOTE="XX"))
            self.assertEqual(multi.samples[0]["PL"], (90, 80, 70, 60, 0, 40))
            self.assertEqual(export.phase(str(multi)), ("2|1", "2", "READ"))
            self.assertEqual(export.phase(str(partial)), (".|1", "2", "READ"))
            self.assertEqual(export.phase(str(unphased)), ("0/1", ".", "UNPHASED"))
        subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=self.dest, check=True)

    def test_incompatible_phase_tag_stops_publication(self):
        old = self.vcf(
            "production", {"chr1": "0|1:2:FAMILY:12", "chrX": "1:.:INELIGIBLE:9"}, phs_number="."
        )
        self.spec["contigs"]["chrX"] = old["chrX"]
        with self.assertRaisesRegex(ValueError, "FORMAT/PHS"):
            export.convert(self.work, "H1", self.spec)
        self.assertFalse(export.completed(self.work, "H1"))
        self.assertFalse(list((self.work / "pending/bcf").iterdir()))

    def test_swapping_phased_alleles_after_source_verification_is_detected(self):
        rename = export.rename_fields

        def corrupted(line, aliases):
            # Simulate a writer that flips phased allele order on the way into BCF.
            if not line.endswith("\n"):
                line = line.replace("\t1|0:2:READ", "\t0|1:2:READ")
            return rename(line, aliases)

        with patch.object(export, "rename_fields", side_effect=corrupted):
            with self.assertRaisesRegex(ValueError, "BCF round trip differs"):
                export.convert(self.work, "H1", self.spec)
        self.assertFalse(export.completed(self.work, "H1"))
        self.assertFalse(list((self.work / "pending/bcf").iterdir()))

    def test_never_reuse_split_or_stale_receipt(self):
        export.convert(self.work, "H1", self.spec)
        receipt = self.work / "H1.json"
        rec = json.loads(receipt.read_bytes())
        rec.pop("schema")
        receipt.write_text(json.dumps(rec))
        self.assertFalse(export.completed(self.work, "H1"))
        rec["schema"] = export.FINAL_SCHEMA
        rec["contigs"]["chr1"]["bcf"] = "bcf/H1.autosomes.bcf"
        receipt.write_text(json.dumps(rec))
        self.assertFalse(export.completed(self.work, "H1"))
        rec["contigs"]["chr1"]["bcf"] = "bcf/H1.nuclear.bcf"
        rec["contigs"]["chr1"]["source_records_sha256"] = "0" * 64
        receipt.write_text(json.dumps(rec))
        with self.assertRaisesRegex(ValueError, "Stale export receipt"):
            export.publish(self.work, self.dest, self.panel)
        self.assertFalse(self.dest.exists())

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
