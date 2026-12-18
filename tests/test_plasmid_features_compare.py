"""Regression checks for plasmid feature annotation and template comparison."""

import random
import unittest

import main


def synthetic_random(length, seed=1):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


class PlasmidFeatureDetectionTests(unittest.TestCase):
    def test_known_library_part_is_detected_on_synthetic_plasmid(self):
        parts = main.load_feature_library()
        self.assertGreater(len(parts), 100)
        part = next(
            item for item in parts
            if item.get("name") == "T7 promoter" and item.get("sequence")
        )
        plasmid = synthetic_random(200, 3) + part["sequence"] + synthetic_random(200, 4)

        features = main.detect_common_plasmid_features(plasmid, "circular")

        hits = [item for item in features if item["name"] == "T7 promoter"]
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["type"], "promoter")
        self.assertEqual(hits[0]["start"], 201)
        self.assertEqual(hits[0]["end"], 200 + len(part["sequence"]))

    def test_plasmid_type_profile_filters_unexpected_parts(self):
        parts = main.load_feature_library()
        t7 = next(item for item in parts if item.get("name") == "T7 promoter")
        primer = next(item for item in parts if item.get("name") == "RV primer4")
        plasmid = (
            synthetic_random(120, 5)
            + t7["sequence"]
            + synthetic_random(120, 6)
            + primer["sequence"]
            + synthetic_random(120, 7)
        )
        generic = main.detect_common_plasmid_features(plasmid, "circular", "generic")
        generic_names = {item["name"] for item in generic}
        self.assertIn("T7 promoter", generic_names)
        self.assertIn("RV primer4", generic_names)

        typed = main.detect_common_plasmid_features(plasmid, "circular", "pet22b")
        typed_names = {item["name"] for item in typed}
        self.assertIn("T7 promoter", typed_names)
        self.assertNotIn("RV primer4", typed_names)


class PlasmidTemplateCompareTests(unittest.TestCase):
    def setUp(self):
        self.random_seq = synthetic_random(300, 11)
        self.dna_template = {
            "name": "SYNTHETIC_DNA_TEMPLATE",
            "seq": self.random_seq,
            "is_aa": False,
            "category": "Synthetic examples"
        }

    def test_dna_template_detects_snp_and_inframe_insertion(self):
        mutated = list(self.random_seq)
        mutated[100] = "A" if mutated[100] != "A" else "C"
        modified = "".join(mutated[:120]) + "GGG" + "".join(mutated[120:])
        plasmid = synthetic_random(100, 21) + modified + synthetic_random(100, 22)

        result = main.compare_template_to_plasmid(plasmid, "circular", self.dna_template)

        self.assertEqual(result["method"], "dna_alignment")
        self.assertEqual(result["summary"]["substitutions"], 1)
        self.assertEqual(result["summary"]["insertions"], 1)
        self.assertEqual(result["summary"]["frameshift"], False)
        self.assertEqual(result["match"]["strand"], "+")
        self.assertTrue(result["nt_alignment"]["wt_aligned"])

    def test_dna_template_detects_frameshift_deletion(self):
        modified = self.random_seq[:100] + self.random_seq[101:]
        plasmid = synthetic_random(100, 31) + modified + synthetic_random(100, 32)

        result = main.compare_template_to_plasmid(plasmid, "circular", self.dna_template)

        self.assertEqual(result["summary"]["deletions"], 1)
        self.assertTrue(result["summary"]["frameshift"])

    def test_dna_template_detects_truncation(self):
        modified = self.random_seq[:-25]
        plasmid = synthetic_random(100, 41) + modified + synthetic_random(100, 42)

        result = main.compare_template_to_plasmid(plasmid, "circular", self.dna_template)

        self.assertGreaterEqual(result["summary"]["truncation_3"], 1)
        self.assertLess(result["match"]["coverage_template"], 1.0)
        truncation_events = [
            event for event in result["events"] if event["type"] == "truncation_3"
        ]
        self.assertGreater(truncation_events[0]["length"], 10)

    def test_dna_template_finds_reverse_strand_match(self):
        plasmid = (
            synthetic_random(100, 51)
            + main.reverse_complement_seq(self.random_seq)
            + synthetic_random(100, 52)
        )

        result = main.compare_template_to_plasmid(plasmid, "circular", self.dna_template)

        self.assertEqual(result["match"]["strand"], "-")
        self.assertEqual(result["summary"]["substitutions"], 0)

    def test_aa_template_matches_translated_cds_with_substitution(self):
        codon_source = "ATG" + "".join(
            ["GCT", "GAA", "TTT", "AAA", "CGT", "TGG", "GAC", "CAG"] * 4
        ) + "TAA"
        aa_template = main.translate_dna(codon_source, 0).rstrip("*")
        template = {
            "name": "SYNTHETIC_AA_TEMPLATE",
            "seq": aa_template,
            "is_aa": True,
            "category": "Synthetic examples"
        }
        mutated_codons = list(codon_source)
        mutated_codons[30] = "A" if mutated_codons[30] != "A" else "C"
        modified = "".join(mutated_codons)
        plasmid = synthetic_random(90, 61) + modified + synthetic_random(90, 62)

        result = main.compare_template_to_plasmid(plasmid, "circular", template)

        self.assertEqual(result["method"], "aa_orf_alignment")
        self.assertIn("aa_alignment", result)
        self.assertIsNone(result["nt_alignment"])
        self.assertTrue(result["candidates"])
        self.assertEqual(result["summary"]["substitutions"], 1)


if __name__ == "__main__":
    unittest.main()
