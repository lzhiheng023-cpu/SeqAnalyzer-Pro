"""Regression checks using sequences created solely for this public repository."""

import unittest

from main import QuickAlignInput, Template, TestSequence, quick_align


class SyntheticQuickAlignTests(unittest.TestCase):
    def test_aa_query_reports_one_artificial_substitution(self):
        payload = QuickAlignInput(
            template=Template(
                name="SYNTHETIC_AA_REFERENCE",
                seq="MAAAAAAAA",
                is_aa=True,
                category="Synthetic examples",
            ),
            test_seq=TestSequence(
                file_name="synthetic_query.txt",
                seq="MAAAFAAAA",
                is_ab1=False,
            ),
            query_is_aa=True,
        )

        result = quick_align(payload)

        self.assertEqual(result["best_frame"], "AA")
        self.assertIsNone(result["nt_data"])
        self.assertEqual(len(result["aa_data"]["mutations"]), 1)


if __name__ == "__main__":
    unittest.main()
