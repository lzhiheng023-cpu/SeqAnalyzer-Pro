"""Regression checks for local key-mutant records and template AA translation."""

import tempfile
import unittest
from pathlib import Path

import main
from fastapi import HTTPException


class KeyMutantStorageTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.original_key_mutants_file = main.KEY_MUTANTS_FILE
        main.KEY_MUTANTS_FILE = str(Path(self.temp_dir.name) / "key_mutants.json")

    def tearDown(self):
        main.KEY_MUTANTS_FILE = self.original_key_mutants_file
        self.temp_dir.cleanup()

    def test_template_aa_translates_synthetic_dna_and_passes_through_aa(self):
        dna_result = main.get_template_aa_sequence(
            main.TemplateAaInput(seq="ATGGCTGCT", is_aa=False)
        )
        self.assertEqual(dna_result["aa_sequence"], "MAA")

        aa_result = main.get_template_aa_sequence(
            main.TemplateAaInput(seq="MGPH", is_aa=True)
        )
        self.assertEqual(aa_result["aa_sequence"], "MGPH")

    def test_template_aa_rejects_non_dna_template(self):
        with self.assertRaises(HTTPException) as context:
            main.get_template_aa_sequence(
                main.TemplateAaInput(seq="MGPH", is_aa=False)
            )
        self.assertEqual(context.exception.status_code, 400)

    def test_create_link_unlink_and_delete_key_mutant(self):
        created = main.create_key_mutant(
            main.KeyMutantInput(
                name="SYNTHETIC_MUTANT",
                category="Synthetic examples",
                template_name="SYNTHETIC_ENZYME",
                template_is_aa=True,
                aa_sequence="MAAATAA",
                mutations=[
                    main.KeyMutationInput(
                        position=4,
                        wt="T",
                        mut="F",
                        codon="TTT",
                        modified_nt_seq="ATGGCTGCTTTT",
                    )
                ],
            )
        )
        self.assertEqual(created["name"], "SYNTHETIC_MUTANT")
        self.assertEqual(created["mutations"][0]["mut"], "F")
        self.assertEqual(len(main.get_key_mutants()), 1)

        link_payload = main.LinkedResultInput(
            file_name="synthetic_result.ab1",
            source="standard",
            template_name="SYNTHETIC_ENZYME",
            wt_is_aa=True,
            best_frame="+1",
            has_quality=True,
            aa_data={"wt_aligned": "MAAATAA", "test_aligned": "MAAA TAA".replace(" ", "")},
        )
        linked = main.link_key_mutant_result(created["id"], link_payload)
        self.assertEqual(len(linked["linked_results"]), 1)
        link_id = linked["linked_results"][0]["id"]

        unlinked = main.unlink_key_mutant_result(created["id"], link_id)
        self.assertEqual(unlinked["linked_results"], [])

        delete_result = main.delete_key_mutant(created["id"])
        self.assertEqual(delete_result["status"], "success")
        self.assertEqual(main.get_key_mutants(), [])

    def test_duplicate_key_mutant_name_is_rejected(self):
        payload = main.KeyMutantInput(
            name="SYNTHETIC_DUPLICATE",
            category="Synthetic examples",
            template_name="SYNTHETIC_ENZYME",
            template_is_aa=True,
            aa_sequence="MAAA",
            mutations=[main.KeyMutationInput(position=2, wt="A", mut="G")],
        )
        main.create_key_mutant(payload)
        response = main.create_key_mutant(payload)
        self.assertEqual(getattr(response, "status_code", None), 409)


if __name__ == "__main__":
    unittest.main()
