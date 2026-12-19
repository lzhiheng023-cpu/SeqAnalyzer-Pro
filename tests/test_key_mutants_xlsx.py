"""Regression checks for key-mutant XLSX import/export."""

import base64
import tempfile
import unittest
from pathlib import Path

import main


class KeyMutantXlsxTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.original_db_file = main.DB_FILE
        self.original_key_mutants_file = main.KEY_MUTANTS_FILE
        main.DB_FILE = str(Path(self.temp_dir.name) / "templates.json")
        main.KEY_MUTANTS_FILE = str(Path(self.temp_dir.name) / "key_mutants.json")
        main.save_db([
            {"name": "SYNTHETIC_DEMO_AA", "seq": "MKPGFK", "is_aa": True, "category": "Enzyme A"},
            {"name": "SYNTHETIC_DEMO_DNA", "seq": "ATGGCTGCTTAA", "is_aa": False, "category": "Enzyme B"},
        ])

    def tearDown(self):
        main.DB_FILE = self.original_db_file
        main.KEY_MUTANTS_FILE = self.original_key_mutants_file
        self.temp_dir.cleanup()

    def _payload(self, sheets):
        content = main.build_xlsx_workbook(sheets)
        return main.XlsxImportInput(
            file_name="synthetic_key_mutants.xlsx",
            content_base64=base64.b64encode(content).decode("ascii"),
        )

    def test_import_sheets_and_skip_invalid_rows(self):
        payload = self._payload([
            (
                "Enzyme A",
                [
                    ["id", "template", "type", "mutations", "aa_sequence"],
                    ["SYNTH_MUTANT_1", "SYNTHETIC_DEMO_AA", "aa", "K2R(CGC); G4W(TGG)", "MKPGFK"],
                    ["SYNTH_BAD_CODON", "SYNTHETIC_DEMO_AA", "aa", "G4W(CAT)", "MKPGFK"],
                    ["SYNTH_MUTANT_1", "SYNTHETIC_DEMO_AA", "aa", "K2R", "MKPGFK"],
                    ["SYNTH_BAD_POS", "SYNTHETIC_DEMO_AA", "aa", "K99R", "MKPGFK"],
                ],
            ),
            (
                "Enzyme B",
                [
                    ["SYNTH_MUTANT_2", "SYNTHETIC_DEMO_DNA", "dna", "A2V(GTT)", ""],
                ],
            ),
        ])

        result = main.import_key_mutants_xlsx(payload)

        self.assertEqual(result["added"], 2)
        self.assertEqual(len(result["skipped"]), 3)
        records = {item["name"]: item for item in main.load_key_mutants()}
        self.assertEqual(records["SYNTH_MUTANT_1"]["category"], "Enzyme A")
        self.assertTrue(records["SYNTH_MUTANT_1"]["template_is_aa"])
        self.assertEqual(
            [item["codon"] for item in records["SYNTH_MUTANT_1"]["mutations"]],
            ["CGC", "TGG"],
        )
        self.assertEqual(records["SYNTH_MUTANT_2"]["category"], "Enzyme B")
        self.assertFalse(records["SYNTH_MUTANT_2"]["template_is_aa"])
        self.assertEqual(records["SYNTH_MUTANT_2"]["aa_sequence"], "MAA*")
        self.assertEqual(records["SYNTH_MUTANT_2"]["linked_results"], [])

        duplicate = main.import_key_mutants_xlsx(payload)
        self.assertEqual(duplicate["added"], 0)
        self.assertEqual(len(main.load_key_mutants()), 2)

    def test_export_all_selected_category_and_round_trip(self):
        main.import_key_mutants_xlsx(self._payload([
            ("Enzyme A", [
                ["id", "template", "type", "mutations", "aa_sequence"],
                ["SYNTH_MUTANT_1", "SYNTHETIC_DEMO_AA", "aa", "K2R(CGC); G4W(TGG)", "MKPGFK"],
            ]),
            ("Enzyme B", [
                ["id", "template", "type", "mutations", "aa_sequence"],
                ["SYNTH_MUTANT_2", "SYNTHETIC_DEMO_DNA", "dna", "A2V(GTT)", "MAA"],
            ]),
        ]))

        all_sheets = main.parse_xlsx_workbook(main.export_key_mutants_xlsx(None).body)
        self.assertEqual([name for name, _ in all_sheets], ["Enzyme A", "Enzyme B"])
        self.assertEqual(all_sheets[0][1][0], ["id", "template", "type", "mutations", "aa_sequence"])
        self.assertEqual(all_sheets[0][1][1], [
            "SYNTH_MUTANT_1", "SYNTHETIC_DEMO_AA", "aa", "K2R(CGC); G4W(TGG)", "MKPGFK",
        ])

        selected = main.parse_xlsx_workbook(main.export_key_mutants_xlsx("Enzyme B").body)
        self.assertEqual([name for name, _ in selected], ["Enzyme B"])
        self.assertEqual(selected[0][1][1][0], "SYNTH_MUTANT_2")

        main.KEY_MUTANTS_FILE = str(Path(self.temp_dir.name) / "key_mutants_copy.json")
        exported = main.build_xlsx_workbook(all_sheets)
        reimported = main.import_key_mutants_xlsx(main.XlsxImportInput(
            file_name="roundtrip.xlsx",
            content_base64=base64.b64encode(exported).decode("ascii"),
        ))
        self.assertEqual(reimported["added"], 2)
        self.assertEqual(len(main.load_key_mutants()), 2)

    def test_download_template_is_importable(self):
        response = main.download_key_mutant_xlsx_template()
        sheets = main.parse_xlsx_workbook(response.body)

        self.assertTrue(sheets)
        self.assertEqual(sheets[0][1][0], ["id", "template", "type", "mutations", "aa_sequence"])
        result = main.import_key_mutants_xlsx(main.XlsxImportInput(
            file_name="template.xlsx",
            content_base64=base64.b64encode(response.body).decode("ascii"),
        ))
        self.assertEqual(result["added"], 2)
        self.assertEqual(result["skipped"], [])


if __name__ == "__main__":
    unittest.main()
