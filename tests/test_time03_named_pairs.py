"""Replay the registered names and the two frozen numerical receiver controls."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT = ROOT / "experiments" / "EXP-time03-clock-transfer" / "named-pairs"


def run_script(name, *args):
    return subprocess.check_output([sys.executable, name, *args], cwd=EXPERIMENT)


class NamedClockPairsTest(unittest.TestCase):
    def test_registered_source_and_all_four_events(self):
        registered = json.loads((EXPERIMENT / "events.json").read_bytes())
        self.assertEqual(json.loads(run_script("named_events.py")), registered)

    def test_frozen_predictions_and_both_synthetic_controls(self):
        controls = EXPERIMENT / "controls"
        locks = json.loads((controls / "locks.json").read_bytes())
        for name in ("optical", "equal_step"):
            with self.subTest(source=name):
                cal, frozen, held, result = (controls / f"{name}-{kind}.json"
                                             for kind in ("calibration", "frozen", "holdout", "result"))
                self.assertEqual(run_script("control_receiver.py", name, "calibration"), cal.read_bytes())
                self.assertEqual(run_script("control_receiver.py", name, "holdout"), held.read_bytes())
                self.assertEqual(run_script("forecast.py", "predict", cal), frozen.read_bytes())
                digest = hashlib.sha256(frozen.read_bytes()).hexdigest()
                self.assertEqual(digest, locks[name]["sha256"])
                actual = json.loads(run_script("forecast.py", "score", cal, frozen, digest, held))
                self.assertEqual(actual, json.loads(result.read_bytes()))
                self.assertEqual(actual[name], "COMPATIBLE")
                rival = "equal_step" if name == "optical" else "optical"
                self.assertEqual(actual[rival], "EXCLUDED")
