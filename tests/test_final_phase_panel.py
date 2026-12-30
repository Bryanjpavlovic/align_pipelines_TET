"""Regression checks on the frozen panel recipe and tiny local fixtures."""

import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

FINAL = Path(__file__).resolve().parents[1] / "scripts/wgs_phasing/cohort/final"
sys.path.insert(0, str(FINAL))
import panel_integrate as integration
import panel_products
import panel_resolve
import panel_run

sys.path.pop(0)


class FinalPanelTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_scope_and_masks(self):
        tasks = panel_run.tasks()
        self.assertEqual(len(tasks), len(set(tasks)))
        retained = set(panel_run.manifest()["donors"]) - {d for d, _ in tasks}
        self.assertEqual(retained, {"H1", "H9", "KOLF", "CongoA4B", "Chinobo", "JOS3C1"})
        for donor, chrom in tasks:
            spec = panel_run.spec_for(donor, chrom)
            integration.NativeMask(spec, spec["length"])
            self.assertEqual(spec["expected_parents"] or {}, integration.PARENTS.get(donor, {}))
            self.assertEqual(spec["expected_hic"], integration.HIC_EXPERIMENTS.get(donor))
        with gzip.open(FINAL / "barney_windows.json.gz") as f:
            windows = json.load(f)
        self.assertEqual(set(windows), {c for d, c in tasks if d == "C8861"})
        self.assertEqual(sum(map(len, windows.values())), 254)
        for chrom, rows in windows.items():
            spec = panel_run.spec_for("C8861", chrom)
            cuts = integration.NativeMask(spec, spec["length"]).intervals
            for row in rows:
                for start, end in row["intervals"]:
                    self.assertTrue(all(end <= lo or start >= hi for lo, hi in cuts), chrom)

    def test_bonobo_repair_only_reorders(self):
        panel = panel_run.manifest()
        registry = panel["references"]["bonobo"]
        lengths = registry["nuclear_lengths"]
        native = list(reversed(registry["autosomes"]))
        order = native + [registry["x_contig"], registry["y_contig"]]
        ref = self.root / "ref"
        manifest, artifact = self.root / "manifest", self.root / "artifact"
        manifest.write_text(
            json.dumps(
                dict(registry, species="bonobo", autosomes=native, nuclear_contigs=order, lengths=lengths)
            )
        )
        artifact.write_text(
            json.dumps(
                dict(
                    reference=str(ref),
                    reference_manifest=str(manifest),
                    reference_manifest_sha256=panel_resolve.sha256(manifest),
                )
            )
        )
        fai = ref.with_suffix(".fai")
        fai.write_text("".join(f"{c}\t{lengths[c]}\n" for c in order))
        for donor in ("Chinobo", "CongoA4B"):
            cfg = dict(panel["donors"][donor], old_final={"artifact": str(artifact)})
            fixed, proof = panel_resolve.normalized_config(cfg, registry)
            self.assertEqual(fixed["autosomes"], native)
            self.assertEqual(cfg["autosomes"], registry["autosomes"])
            self.assertTrue(proof["order_changed"])
            with self.assertRaisesRegex(ValueError, "order-only"):
                panel_resolve.normalized_config(dict(cfg, autosomes=native[:-1] + ["foreign"]), registry)
        fai.write_text("".join(f"{c}\t{lengths[c] + 1}\n" for c in order))
        with self.assertRaisesRegex(ValueError, "lengths"):
            panel_resolve.normalized_config(cfg, registry)

    def test_chimp_mask_splits_blocks_and_excludes_overlapping_deletion(self):
        spec = panel_run.spec_for("C8861", "CM054450.2")
        mask = integration.NativeMask(spec, spec["length"])
        lo, hi = 18028495, 21442929
        keys = [(p, "A", "T") for p in (lo, lo + 1, hi, hi + 1)]
        calls = {key: (1, 0, "READ") for key in keys + [(lo, "AC", "A")]}
        split = integration.split_at_mask(calls, mask)
        self.assertEqual(set(split), {keys[0], keys[-1]})
        self.assertNotEqual(split[keys[0]][0], split[keys[-1]][0])

    def test_read_block_allows_whole_flip_only(self):
        a, b = (1, "A", "C"), (5, "T", "G")
        reads = {a: (1, 1, "READ"), b: (1, 0, "READ")}
        flipped = {a: (1, 0, "READ"), b: (1, 1, "READ")}
        integration.assert_constraints(reads, flipped, "READ")
        for bad in ({a: flipped[a]}, {**flipped, b: (5, 1, "READ")}, {**flipped, b: flipped[a]}):
            with self.assertRaises(ValueError):
                integration.assert_constraints(reads, bad, "READ")
            with self.assertRaises(ValueError):
                panel_products._check_reads(bad, set(reads), reads)
