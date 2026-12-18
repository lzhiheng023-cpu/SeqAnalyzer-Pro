"""Regression checks for nucleotide reading-frame metadata used by codon underlines."""

import random
import unittest

import main


def synthetic_dna(length, seed=1):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


class CodonFrameTests(unittest.TestCase):
    def setUp(self):
        self.gene = synthetic_dna(300, 9)
        self.template = {
            "name": "SYNTHETIC_FRAME_TEMPLATE",
            "seq": self.gene,
            "is_aa": False,
            "category": "Synthetic examples"
        }

    def test_sanger_forward_frame_offset_includes_leading_flank(self):
        test_item = {
            "file_name": "synthetic.txt",
            "seq": synthetic_dna(20, 10) + self.gene + synthetic_dna(20, 11),
            "is_ab1": False
        }
        result = main.process_single_seq(
            test_item, [self.template], False, self.template["name"], None
        )

        self.assertEqual(result["nt_strand"], "+")
        self.assertEqual(result["nt_frame_offset"], 20 % 3)

    def test_sanger_reverse_frame_offset_is_zero_for_aligned_gene(self):
        test_item = {
            "file_name": "synthetic_reverse.txt",
            "seq": main.reverse_complement_seq(self.gene),
            "is_ab1": False
        }
        result = main.process_single_seq(
            test_item, [self.template], False, self.template["name"], None
        )

        self.assertEqual(result["nt_strand"], "-")
        self.assertEqual(result["nt_frame_offset"], 0)

    def test_plasmid_comparison_exposes_template_reading_frame(self):
        plasmid = synthetic_dna(100, 21) + self.gene + synthetic_dna(100, 22)
        result = main.compare_template_to_plasmid(
            plasmid, "circular", self.template
        )

        self.assertEqual(result["nt_alignment"]["test_frame_offset"], 0)


if __name__ == "__main__":
    unittest.main()
