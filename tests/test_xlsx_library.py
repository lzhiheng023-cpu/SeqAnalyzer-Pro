"""Regression checks for multi-sheet XLSX template import and export."""

import base64
import tempfile
import unittest
from pathlib import Path

import main


class XlsxLibraryTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.original_db_file = main.DB_FILE
        main.DB_FILE = str(Path(self.temp_dir.name) / "templates.json")

    def tearDown(self):
        main.DB_FILE = self.original_db_file
        self.temp_dir.cleanup()

    def test_workbook_round_trip_preserves_sheets_and_rows(self):
        content = main.build_xlsx_workbook([
            (
                "RED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_RED_AA", "aa", "MAAAA"],
                    ["SYN_RED_DNA", "dna", "ATGGCTGCTTAA"]
                ]
            ),
            (
                "IRED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_IRED_AA", "AA", "MGPH"]
                ]
            )
        ])

        sheets = main.parse_xlsx_workbook(content)

        self.assertEqual([name for name, _ in sheets], ["RED", "IRED"])
        self.assertEqual(sheets[0][1][1], ["SYN_RED_AA", "aa", "MAAAA"])
        self.assertEqual(sheets[1][1][1], ["SYN_IRED_AA", "AA", "MGPH"])

    def test_import_adds_multiple_categories_and_skips_invalid_rows(self):
        content = main.build_xlsx_workbook([
            (
                "RED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_RED_1", "aa", "MAAAA"],
                    ["SYN_BAD", "unknown", "ATGG"],
                    ["SYN_RED_2", "dna", "ATGGCT"]
                ]
            ),
            (
                "IRED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_IRED_1", "AA", "MGPHTAA"]
                ]
            )
        ])
        payload = main.XlsxImportInput(
            file_name="synthetic.xlsx",
            content_base64=base64.b64encode(content).decode("ascii")
        )

        result = main.import_templates_xlsx(payload)

        self.assertEqual(result["added"], 3)
        self.assertEqual(len(result["skipped"]), 1)
        stored = main.load_db()
        self.assertEqual(len(stored), 3)
        by_name = {item["name"]: item for item in stored}
        self.assertEqual(by_name["SYN_RED_1"]["category"], "RED")
        self.assertTrue(by_name["SYN_RED_1"]["is_aa"])
        self.assertFalse(by_name["SYN_RED_2"]["is_aa"])
        self.assertEqual(by_name["SYN_IRED_1"]["category"], "IRED")
        self.assertTrue(by_name["SYN_IRED_1"]["is_aa"])

        duplicate = main.import_templates_xlsx(payload)
        self.assertEqual(duplicate["added"], 0)
        self.assertEqual(len(main.load_db()), 3)

    def test_export_all_and_selected_category(self):
        content = main.build_xlsx_workbook([
            (
                "RED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_RED_1", "aa", "MAAAA"]
                ]
            ),
            (
                "IRED",
                [
                    ["id", "type", "sequence"],
                    ["SYN_IRED_1", "dna", "ATGGCT"]
                ]
            )
        ])
        main.import_templates_xlsx(main.XlsxImportInput(
            content_base64=base64.b64encode(content).decode("ascii")
        ))

        exported_all = main.export_templates_xlsx(None)
        all_sheets = main.parse_xlsx_workbook(exported_all.body)
        self.assertEqual(sorted(name for name, _ in all_sheets), ["IRED", "RED"])

        exported_selected = main.export_templates_xlsx("RED")
        selected_sheets = main.parse_xlsx_workbook(exported_selected.body)
        self.assertEqual(len(selected_sheets), 1)
        self.assertEqual(selected_sheets[0][0], "RED")
        self.assertEqual(selected_sheets[0][1][0], ["id", "type", "sequence"])
        self.assertEqual(selected_sheets[0][1][1][0], "SYN_RED_1")

    def test_import_template_download_has_expected_headers(self):
        response = main.download_template_xlsx()
        sheets = main.parse_xlsx_workbook(response.body)

        self.assertTrue(sheets)
        self.assertEqual(sheets[0][1][0], ["id", "type", "sequence"])


if __name__ == "__main__":
    unittest.main()
