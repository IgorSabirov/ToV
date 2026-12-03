import sys
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path("tools").resolve()))
import intake


class UnicodeSourceLines(unittest.TestCase):
    def test_intake_counts_and_preserves_unicode_line_boundaries(self):
        raw = "Higgs\u2028QCD\nscalar\u2029glueball\r\nfinal".encode("utf-8")
        lines = intake.source_lines(raw)
        self.assertEqual(lines, ["Higgs", "QCD", "scalar", "glueball", "final"])
        kept = intake.source_lines(raw, keepends=True)
        self.assertEqual("".join(kept).encode("utf-8"), raw)

        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(intake, "download", return_value=raw):
                target = intake.prepare(
                    "SRC-UTF8-BOUNDARIES",
                    "example/donor",
                    "0" * 40,
                    "unicode-source.txt",
                    None,
                    Path(tmp),
                )
            import json
            record = json.loads((target / "source.json").read_text(encoding="utf-8"))
            self.assertEqual(record["line_count"], 5)
            self.assertEqual(record["excerpts"][0]["lines"], [1, 5])
            self.assertEqual((target / "source.txt").read_bytes(), raw)


if __name__ == "__main__":
    unittest.main()
