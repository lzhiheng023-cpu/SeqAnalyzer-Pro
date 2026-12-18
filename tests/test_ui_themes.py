import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INDEX_HTML = ROOT / "index.html"

EXPECTED_THEME_COUNT = 67
CORE_SELECTORS = (
    ".alignment-result",
    ".alignment-block",
    ".alignment-line",
    ".match-symbol",
    ".alignment-mutation",
    ".alignment-low",
    ".codon-base",
    ".aa-sequence-map",
    ".aa-residue",
    ".plasmid-sequence-view",
    ".plasmid-hover-card",
    ".plasmid-map-host",
)


class UiThemeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.html = INDEX_HTML.read_text(encoding="utf-8")
        match = re.search(
            r'<script id="uiThemeData" type="application/json">(.*?)</script>',
            cls.html,
            re.S,
        )
        cls.themes = json.loads(match.group(1)) if match else []

    def test_all_67_themes_are_embedded_with_unique_slugs(self):
        self.assertEqual(len(self.themes), EXPECTED_THEME_COUNT)
        slugs = [theme["slug"] for theme in self.themes]
        self.assertEqual(len(set(slugs)), EXPECTED_THEME_COUNT)
        for theme in self.themes:
            self.assertTrue(theme["name"])
            self.assertTrue(theme["category"])
            self.assertTrue(theme["css"].strip())

    def test_theme_selector_and_persistence_hooks_exist(self):
        self.assertIn('id="uiThemeSelect"', self.html)
        self.assertIn("页面风格", self.html)
        self.assertIn("seqAnalyzerUiTheme", self.html)
        self.assertIn("activeUiThemeStyle", self.html)
        self.assertIn('select:not(#uiThemeSelect)', self.html)

    def test_theme_css_has_balanced_braces_and_no_core_ui_selectors(self):
        for theme in self.themes:
            css = theme["css"]
            self.assertEqual(css.count("{"), css.count("}"), theme["slug"])
            for selector in CORE_SELECTORS:
                self.assertNotIn(selector, css, f"{theme['slug']} must not target {selector}")

    def test_core_ui_preservation_rules_are_applied(self):
        self.assertIn("UI_THEME_CORE_PRESERVE_CSS", self.html)
        self.assertIn(".plasmid-map-host svg text", self.html)
        self.assertIn(".aa-sequence-map .empty-note", self.html)


if __name__ == "__main__":
    unittest.main()
