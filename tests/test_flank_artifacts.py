"""Tests for flagging barcodes that carry leftover flank bases.

Sequences are taken from the 2026-12-11 BCx analysis, where errors near the
barcode-proximal ends of the flanks left flank bases attached to the barcode.

Run from the repository root with: python -m unittest discover -s tests -v
"""

import csv
import shutil
import tempfile
import unittest
from pathlib import Path

from barcode_from_bun_csv import flag_flank_artifacts, process_one_csv

UP = "TCATGCATGAGCTCAGCG"
DN = "GTGCCCCACAAGAGGTT"
PARENT = "TCACATCAACGTCAGGTTGCTTGA"
OTHER = "GGCCACTATAGTTGTGGTGGGATC"
SETTINGS = dict(upstream=UP, downstream=DN, max_upstream_extra=7, max_downstream_extra=6)
FLAG_ONLY = {**SETTINGS, "action": "flag"}
MERGE = {**SETTINGS, "action": "merge"}


def clusters(counts, members=None):
    members = members or {}
    return {
        bc: {"collapsed_count": n, "members": [bc] + members.get(bc, []), "is_real": True}
        for bc, n in counts.items()
    }


class FlankArtifactTests(unittest.TestCase):
    def test_flags_upstream_downstream_and_both_sided_artifacts(self):
        artifacts = {
            "GCAGCG" + PARENT: ("GCAGCG", ""),            # upstream TCAGCG with T->G
            "TAGCG" + PARENT: ("TAGCG", ""),              # upstream CAGCG with C->A
            PARENT + "GTGCCA": ("", "GTGCCA"),            # downstream GTGCCC with C->A
            PARENT + "GTGT": ("", "GTGT"),                # downstream GTGC with C->T
            "GCAGCG" + PARENT + "GTGCCA": ("GCAGCG", "GTGCCA"),
        }
        info = clusters({PARENT: 1000, OTHER: 300, **{a: 5 for a in artifacts}})
        flagged = flag_flank_artifacts(info, **SETTINGS)
        self.assertEqual(set(flagged), set(artifacts))
        for seq, (up, dn) in artifacts.items():
            self.assertFalse(info[seq]["is_real"])
            self.assertEqual(info[seq]["flank_artifact_of"], PARENT)
            self.assertEqual((info[seq]["flank_artifact_upstream_fragment"],
                              info[seq]["flank_artifact_downstream_fragment"]), (up, dn))
        self.assertTrue(info[PARENT]["is_real"])
        self.assertTrue(info[OTHER]["is_real"])

    def test_core_may_match_a_parent_cluster_member_or_differ_by_one_substitution(self):
        variant = PARENT[:20] + "G" + PARENT[21:]  # Starcode member of the parent cluster
        via_member = "ACG" + variant + "GTGCT"
        one_sub = PARENT[:5] + "T" + PARENT[6:]   # not in any cluster
        via_sub = "GCAGCG" + one_sub
        info = clusters({PARENT: 1000, via_member: 1, via_sub: 1}, members={PARENT: [variant]})
        flagged = flag_flank_artifacts(info, **SETTINGS)
        self.assertEqual(set(flagged), {via_member, via_sub})

    def test_unrelated_or_non_flank_extensions_are_not_flagged(self):
        not_flank = "AAAAAA" + PARENT                # prefix does not resemble the upstream end
        two_errors = "GAAGCG" + PARENT              # 2 mismatches vs TCAGCG
        too_long = "TCATGCAGCG" + PARENT            # 10 extra bases > max_upstream_extra (7)
        info = clusters({PARENT: 1000, OTHER: 900, not_flank: 5, two_errors: 5, too_long: 5})
        self.assertEqual(flag_flank_artifacts(info, **SETTINGS), {})

    def test_parent_must_be_more_abundant_and_real(self):
        artifact = "GCAGCG" + PARENT
        info = clusters({PARENT: 10, artifact: 6})  # 10 < 2 x 6
        self.assertEqual(flag_flank_artifacts(info, **SETTINGS), {})
        info = clusters({PARENT: 100, artifact: 6})
        info[PARENT]["is_real"] = False
        self.assertEqual(flag_flank_artifacts(info, **SETTINGS), {})

    def test_flag_mode_report_columns_and_real_flag(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            in_csv = tmp / "s_bun_matches.csv"
            rows = [PARENT] * 20 + ["GCAGCG" + PARENT] * 3 + [OTHER] * 4
            with open(in_csv, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["read_id", "barcode", "barcode_len"])
                for i, bc in enumerate(rows):
                    w.writerow([f"r{i}", bc, len(bc)])
            report = tmp / "report.csv"
            stats = process_one_csv(
                in_csv=in_csv, out_csv=tmp / "aug.csv", out_barcode_report=report, expected_len=24,
                min_barcode_len=1, max_barcode_len=100, include_empty=False, min_real_barcode_count=3,
                collapse_barcodes=False, collapse_max_distance=3, starcode_path="", starcode_cluster_ratio=3.0,
                starcode_clustering_algorithm="message_passing", starcode_threads=1,
                flank_artifact_settings=FLAG_ONLY,
            )
            with open(report, newline="") as fh:
                by_bc = {r["barcode"]: r for r in csv.DictReader(fh)}
        self.assertEqual(stats["flank_artifact_barcodes"], 1)
        self.assertEqual(stats["flank_artifact_reads"], 3)
        self.assertEqual(stats["real_unique_barcodes"], 2)
        art = by_bc["GCAGCG" + PARENT]
        self.assertEqual(art["is_real_barcode"], "false")
        self.assertEqual(art["flank_artifact_of"], PARENT)
        self.assertEqual(art["flank_artifact_upstream_fragment"], "GCAGCG")
        self.assertEqual(by_bc[PARENT]["is_real_barcode"], "true")
        self.assertEqual(by_bc[PARENT]["flank_artifact_of"], "")

    def run_report(self, rows, collapse, min_real=3, flank=SETTINGS):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            in_csv = tmp / "s_bun_matches.csv"
            with open(in_csv, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["read_id", "barcode", "barcode_len"])
                for i, bc in enumerate(rows):
                    w.writerow([f"r{i}", bc, len(bc)])
            report = tmp / "report.csv"
            stats = process_one_csv(
                in_csv=in_csv, out_csv=tmp / "aug.csv", out_barcode_report=report, expected_len=24,
                min_barcode_len=1, max_barcode_len=100, include_empty=False, min_real_barcode_count=min_real,
                collapse_barcodes=collapse, collapse_max_distance=3,
                starcode_path=shutil.which("starcode") or "", starcode_cluster_ratio=3.0,
                starcode_clustering_algorithm="message_passing", starcode_threads=1,
                flank_artifact_settings=flank,
            )
            with open(report, newline="") as fh:
                return stats, {r["barcode"]: r for r in csv.DictReader(fh)}

    def test_min_real_count_and_not_real_reasons_without_collapsing(self):
        stats, rep = self.run_report([PARENT] * 20 + ["GCAGCG" + PARENT] * 3 + [OTHER] * 2, collapse=False,
                                     flank=FLAG_ONLY)
        self.assertEqual(stats["real_unique_barcodes"], 1)
        self.assertEqual(rep[PARENT]["not_real_reason"], "")
        self.assertEqual(rep["GCAGCG" + PARENT]["not_real_reason"], "flank_artifact")
        self.assertEqual(rep[OTHER]["not_real_reason"], "below_min_real_barcode_count")
        self.assertEqual(rep[OTHER]["is_real_barcode"], "false")

    @unittest.skipUnless(shutil.which("starcode"), "Requires starcode on PATH")
    def test_min_real_count_applies_to_starcode_canonical_clusters(self):
        variant = PARENT[:10] + "A" + PARENT[11:] if PARENT[10] != "A" else PARENT[:10] + "C" + PARENT[11:]
        singleton = "ACGTACGTACGTACGTACGTACGT"
        rows = [PARENT] * 30 + [variant] * 2 + [OTHER] * 4 + [singleton]
        stats, rep = self.run_report(rows, collapse=True)
        self.assertEqual(rep[PARENT]["count"], "32")           # variant collapsed into parent
        self.assertEqual(rep[PARENT]["is_real_barcode"], "true")
        self.assertEqual(rep[OTHER]["is_real_barcode"], "true")
        self.assertEqual(rep[singleton]["is_real_barcode"], "false")
        self.assertEqual(rep[singleton]["not_real_reason"], "below_min_real_barcode_count")
        self.assertEqual(rep[PARENT]["real_barcode_method"], "starcode_canonical_cluster+min_real_barcode_count")
        self.assertEqual(stats["real_unique_barcodes"], 2)
        # min_real_barcode_count: 1 restores "every canonical cluster is real".
        stats, rep = self.run_report(rows, collapse=True, min_real=1)
        self.assertEqual(rep[singleton]["is_real_barcode"], "true")
        self.assertEqual(stats["real_unique_barcodes"], 3)

    def test_merge_mode_folds_artifact_reads_into_parent(self):
        art_up, art_dn = "GCAGCG" + PARENT, PARENT + "GTGCCA"
        rows = [PARENT] * 20 + [art_up] * 3 + [art_dn] * 2 + [OTHER] * 4
        stats, rep = self.run_report(rows, collapse=False, flank=MERGE)
        self.assertNotIn(art_up, rep)
        self.assertNotIn(art_dn, rep)
        parent = rep[PARENT]
        self.assertEqual(parent["count"], "25")
        self.assertEqual(parent["exact_count"], "20")
        self.assertEqual(parent["is_real_barcode"], "true")
        self.assertEqual(set(parent["collapsed_from_barcodes"].split(";")), {art_up, art_dn})
        self.assertEqual(parent["collapsed_from_exact_counts"], "3;2")
        self.assertEqual(set(parent["merged_flank_artifacts"].split(";")), {art_up, art_dn})
        self.assertEqual(parent["merged_flank_artifact_reads"], "5")
        self.assertAlmostEqual(float(parent["percent"]), 100 * 25 / 29, places=4)
        self.assertEqual(rep[OTHER]["merged_flank_artifacts"], "")
        self.assertEqual(stats["flank_artifact_barcodes"], 2)
        self.assertEqual(stats["flank_artifact_reads"], 5)
        self.assertEqual(stats["collapsed_unique_barcodes"], 2)
        self.assertEqual(sum(stats["barcode_counts"].values()), 29)  # no reads lost

    def test_merge_can_lift_parent_over_min_real_count(self):
        # Parent alone (2 reads) is below min_real_barcode_count; with its artifact it reaches 3.
        stats, rep = self.run_report([PARENT] * 2 + ["GCAGCG" + PARENT], collapse=False, flank=MERGE)
        self.assertEqual(rep[PARENT]["count"], "3")
        self.assertEqual(rep[PARENT]["is_real_barcode"], "true")

    @unittest.skipUnless(shutil.which("starcode"), "Requires starcode on PATH")
    def test_merge_keeps_artifact_starcode_variants(self):
        art = "GCAGCG" + PARENT
        art_variant = art[:15] + ("A" if art[15] != "A" else "C") + art[16:]
        rows = [PARENT] * 40 + [art] * 9 + [art_variant] * 1 + [OTHER] * 5
        stats, rep = self.run_report(rows, collapse=True, flank=MERGE)
        self.assertEqual(rep[PARENT]["count"], "50")
        self.assertIn(art_variant, rep[PARENT]["collapsed_from_barcodes"].split(";"))
        self.assertEqual(rep[PARENT]["merged_flank_artifact_reads"], "10")
        self.assertEqual(sum(stats["barcode_counts"].values()), 55)

    def test_disabled_settings_leave_report_unchanged(self):
        info = clusters({PARENT: 1000, "GCAGCG" + PARENT: 5})
        self.assertEqual(flag_flank_artifacts(info, UP, DN, 0, 0), {})
        self.assertTrue(all(c["is_real"] for c in info.values()))


if __name__ == "__main__":
    unittest.main()
