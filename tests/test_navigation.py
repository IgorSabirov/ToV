"""Reader routes through the published documents, independent of the index builder."""
import json
from pathlib import Path
import re
import unittest


def links(path):
    targets = re.findall(r'\[[^\]\n]+\]\(([^\s)]+)\)', path.read_text(encoding="utf-8"))
    return {(path.parent / target).resolve() for target in targets if not target.startswith("https://")}


class Navigation(unittest.TestCase):
    def test_discover_questions_from_home(self):
        guide = Path("START_HERE.md")
        cards = {*Path("questions").glob("Q-*.md"), Path("closure/README.md")}
        self.assertIn(guide.resolve(), links(Path("README.md")))
        for card in cards:
            with self.subTest(card=card):
                self.assertIn(card.resolve(), links(guide))
                self.assertIn(guide.resolve(), links(card))

    def test_experiments_and_runs_are_navigable(self):
        index = json.loads(Path("catalog/index.json").read_text())["records"]
        for path in Path("results").glob("*/manifest.json"):
            run = json.loads(path.read_text())
            with self.subTest(run=run["run_id"]):
                record = index[run["run_id"]]
                self.assertEqual(Path(record["path"]), path)
                experiment = index[record["experiment"]]
                self.assertIn(run["run_id"], experiment["referenced_by"])
                protocol = json.loads(Path(experiment["path"]).read_text())
                for question in protocol["question_ids"]:
                    self.assertIn(protocol["id"], index[question]["referenced_by"])
                for source in protocol["sources"]:
                    self.assertIn(protocol["id"], index[source]["referenced_by"])
                    self.assertTrue(Path(index[source]["allocation_record"]).is_file())
