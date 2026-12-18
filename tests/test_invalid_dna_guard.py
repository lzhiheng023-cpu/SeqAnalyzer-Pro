"""Regression checks for mislabeled templates and non-DNA query sequences."""

import unittest

from main import process_single_seq, translate_dna


VALID_DNA_TEMPLATE = {
    "name": "SYNTHETIC_VALID_DNA",
    "seq": "ATGGCTGCTGCTGCTTAA",
    "is_aa": False,
    "category": "Synthetic examples",
}

MISLABELED_AA_TEMPLATE = {
    "name": "SYNTHETIC_AA_AS_DNA",
    "seq": "MGPHGPHGPH",
    "is_aa": False,
    "category": "Synthetic examples",
}

DNA_QUERY = {
    "file_name": "synthetic_dna_query.txt",
    "seq": "ATGGCTGCTGCTGCTTAA",
    "is_ab1": False,
}


class InvalidDnaGuardTests(unittest.TestCase):
    def test_translate_dna_rejects_non_dna_letters_clearly(self):
        with self.assertRaisesRegex(ValueError, "非 DNA 字符"):
            translate_dna("GPH", 0)

    def test_auto_mode_skips_mislabeled_dna_template(self):
        result = process_single_seq(
            DNA_QUERY,
            [MISLABELED_AA_TEMPLATE, VALID_DNA_TEMPLATE],
            True,
            None,
            None,
        )

        self.assertNotIn("error", result)
        self.assertEqual(result["template_name"], "SYNTHETIC_VALID_DNA")

    def test_manual_mode_reports_mislabeled_template_without_crashing(self):
        result = process_single_seq(
            DNA_QUERY,
            [MISLABELED_AA_TEMPLATE],
            False,
            "SYNTHETIC_AA_AS_DNA",
            None,
        )

        self.assertIn("error", result)
        self.assertIn("非 DNA 字符", result["error"])

    def test_auto_mode_reports_when_no_valid_template_remains(self):
        result = process_single_seq(
            DNA_QUERY,
            [MISLABELED_AA_TEMPLATE],
            True,
            None,
            None,
        )

        self.assertIn("error", result)
        self.assertIn("没有有效", result["error"])

    def test_non_dna_query_reports_clear_error(self):
        protein_query = {
            "file_name": "synthetic_aa_query.faa",
            "seq": "MGPHGPHGPH",
            "is_ab1": False,
        }

        result = process_single_seq(
            protein_query,
            [VALID_DNA_TEMPLATE],
            True,
            None,
            None,
        )

        self.assertIn("error", result)
        self.assertIn("非 DNA", result["error"])

    def test_empty_query_reports_clear_error(self):
        empty_query = {
            "file_name": "synthetic_empty.txt",
            "seq": "   \n",
            "is_ab1": False,
        }

        result = process_single_seq(
            empty_query,
            [VALID_DNA_TEMPLATE],
            True,
            None,
            None,
        )

        self.assertIn("error", result)
        self.assertIn("为空", result["error"])


if __name__ == "__main__":
    unittest.main()
