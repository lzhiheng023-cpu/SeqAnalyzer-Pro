"""Regression checks for the merged P5R special skin and local music library."""

import tempfile
import unittest
from pathlib import Path

import main

ROOT = Path(__file__).resolve().parents[1]
INDEX_HTML = ROOT / "index.html"


class P5rMergeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.html = INDEX_HTML.read_text(encoding="utf-8")

    def test_p5r_style_and_scoped_css_are_embedded(self):
        self.assertIn('"p5r-special"', self.html)
        self.assertIn("★ P5R 幻影风格", self.html)
        self.assertIn('<style id="p5rSkinStyles">', self.html)
        self.assertIn("body.p5r-mode {", self.html)
        self.assertIn("body:not(.p5r-mode) .p5r-only", self.html)
        self.assertIn('id="p5rThemeSelect"', self.html)
        self.assertIn("p5ActivateP5rMode", self.html)

    def test_key_mutant_xlsx_and_music_player_controls_exist(self):
        for element_id in (
            "keyMutantExportScope",
            "keyMutantExportButton",
            "keyMutantImportXlsxButton",
            "keyMutantDownloadTemplateButton",
            "keyMutantXlsxInput",
            "p5MusicDock",
            "p5BgmAudio",
            "musicModal",
        ):
            self.assertIn(f'id="{element_id}"', self.html, element_id)

    def test_scan_music_tracks_sorts_discs_and_tracks(self):
        original_music_dir = main.MUSIC_DIR
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "Demo Album [Disc2]").mkdir()
            (root / "Demo Album [Disc1]").mkdir()
            (root / "Demo Album [Disc1]" / "01 Opening.wav").write_bytes(b"RIFF")
            (root / "Demo Album [Disc1]" / "02 Theme.mp3").write_bytes(b"ID3")
            (root / "Demo Album [Disc2]" / "01 Finale.wav").write_bytes(b"RIFF")
            (root / ".DS_Store").write_bytes(b"")
            (root / "cover.jpg").write_bytes(b"")
            main.MUSIC_DIR = str(root)
            try:
                tracks = main.scan_music_tracks()
            finally:
                main.MUSIC_DIR = original_music_dir

        self.assertEqual([track["title"] for track in tracks], ["Opening", "Theme", "Finale"])
        self.assertEqual([track["disc_no"] for track in tracks], [1, 1, 2])
        self.assertEqual(tracks[0]["extension"], "wav")
        self.assertEqual(tracks[1]["extension"], "mp3")


if __name__ == "__main__":
    unittest.main()
