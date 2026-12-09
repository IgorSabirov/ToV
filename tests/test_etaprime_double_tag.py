"""Detector-shaped controls for selection bias. All events are synthetic."""
from copy import deepcopy
import json
from math import sqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "closure" / "candidates"))
import etaprime_double_tag as tag


def boosted(p, beta):
    e, x, y, z = p
    gamma = 1 / sqrt(1 - beta**2)
    return (gamma*(e+beta*x), gamma*(x+beta*e), y, z)


def add_seam(event, port, v, beta, photon_direction, photon_energy):
    """eta' -> eta pi+ pi-, eta -> gamma gamma; boost the measured daughters."""
    event["vertices"][port] = [0, *v]
    pion_e = (tag.ETAPRIME - tag.ETA)/2
    pion_p = sqrt(pion_e**2 - tag.PION**2)
    for sign in (1, -1):
        p = boosted((pion_e, 0, sign*pion_p, 0), beta)
        event["tracks"].append({"id": f"{port}-trk{sign}", "charge": sign,
                                "origin": [0, *v], "p": list(p[1:])})
    q = tag.ETA/2
    gamma_momenta = [boosted((q, 0, 0, sign*q), beta) for sign in (1, -1)]
    gamma_momenta.append((photon_energy, photon_direction*photon_energy, 0, 0))
    for i, (e, x, y, z) in enumerate(gamma_momenta):
        hit = [600, *(a+600*b/e for a, b in zip(v, (x, y, z)))]
        event["clusters"].append({"id": f"{port}-g{i}", "hit": hit, "energy": e})


def trial(tid, mask, directions, coincident=False):
    event = {"trial_id": tid, "mask": mask, "vertices": {}, "tracks": [], "clusters": []}
    aux = {"trial_id": tid, "pol": {}}
    initial = 2 if mask == 5 else 0
    for i, (port, d) in enumerate(zip(tag.PORTS, directions)):
        # Two-body conservation, independent of reconstruction and of the tag cuts.
        w = (25-initial**2-15) / (2*(5-initial*d))
        beta = (initial-w*d)/(5-w)
        v = (0, 0 if coincident else 800*i, 0)
        add_seam(event, port, v, beta, d, w*tag.H)
        aux["pol"][f"{port}-g2"] = "y"
    return event, aux


def controls():
    rows = [trial(name, mask, signs) for name, mask, signs in (
        ("33-left", 3, (-1, -1)), ("33-right", 3, (1, 1)),
        ("55-right", 5, (1, 1)), ("55-left", 5, (-1, -1)),
        ("33-mixed", 3, (-1, 1)))]
    return (
        {"origin": "synthetic_control",
         "calibration": {"id": "test-only", "track_ct_mm": 1, "track_vertex_mm": 1,
                         "photon_ct_mm": 1, "eta_window_MeV": 5},
         "events": [r[0] for r in rows]},
        {"origin": "synthetic_control", "events": [r[1] for r in rows]},
    )


class DoubleTagTest(unittest.TestCase):
    def setUp(self):
        self.run, self.aux = controls()

    def read(self):
        tags = tag.freeze(self.run, "control-digest")
        return tag.read_modes(self.run, tags, self.aux)

    def test_nominal_opposite_and_one_wrong_seam_survive(self):
        report = self.read()
        self.assertEqual(report["tag_counts"], {"double_tag": 5})
        for tid, mask, signs in (("33-left", 3, (-1, -1)), ("33-right", 3, (1, 1)),
                                 ("55-right", 5, (1, 1)), ("55-left", 5, (-1, -1)),
                                 ("33-mixed", 3, (-1, 1))):
            r = report["trials"][tid]
            self.assertEqual(r["photon_status"], "assigned")
            for port, s in zip(tag.PORTS, signs):
                g = r["photons"][port]
                self.assertAlmostEqual(g["direction"][0], s)
                self.assertTrue(g["matches_y"])
                nominal = s == (1 if mask == 5 else -1)
                self.assertEqual(g["within_one_degree"], nominal)
                self.assertEqual(r["recoil"][port]["in_registered_window"], nominal)
                self.assertAlmostEqual(g["energy_over_h"], 3/7 if mask == 5 and s == -1 else 1)
                expected_px = (1 if nominal else -1 if mask == 3 else 17/7)
                self.assertAlmostEqual(r["recoil"][port]["p4_over_h"][1], expected_px)

    def test_missing_extra_photons_and_polarimetry_keep_tags(self):
        self.run["events"][0]["clusters"].pop()
        extra = deepcopy(self.run["events"][1]["clusters"][-1])
        extra.update(id="extra", energy=12)
        self.run["events"][1]["clusters"].append(extra)
        self.aux["events"][0]["pol"].pop("4-5-g2")
        self.aux["events"][2]["pol"] = {}
        self.aux["events"][3]["pol"]["2-3-g2"] = "z"
        report = self.read()
        self.assertEqual(report["tag_counts"], {"double_tag": 5})
        trials = report["trials"]
        self.assertEqual(trials["33-left"]["photon_status"], "missing")
        self.assertEqual(set(trials["33-left"]["recoil"]), set(tag.PORTS))
        self.assertEqual(trials["33-right"]["photon_status"], "extra")
        self.assertEqual(trials["55-right"]["photons"]["2-3"]["polarization"], "unknown")
        self.assertFalse(trials["55-left"]["photons"]["2-3"]["matches_y"])

    def test_ambiguous_no_tag_and_global_object_exclusivity(self):
        event, _ = trial("unresolved", 3, (-1, -1), coincident=True)
        self.run["events"].append(event)
        self.run["events"][0]["tracks"].pop()
        tags = tag.freeze(self.run, "control-digest")["trials"]
        self.assertEqual(tags["unresolved"]["status"], "ambiguous_tags")
        self.assertEqual(tags["33-left"]["status"], "no_disjoint_double_tag")
        a, b = tuple("abcd"), tuple("efgh")
        self.assertEqual(tag.assign_tags([a], [a])["status"], "no_disjoint_double_tag")
        self.assertEqual(tag.assign_tags([a, b], [a])["daughters"]["2-3"], list(b))

    def test_residual_ambiguity_and_timing_failure_do_not_reassign_tags(self):
        for k, photon in enumerate(self.run["events"][0]["clusters"]):
            if photon["id"].endswith("g2"):
                photon["hit"] = [sqrt(600**2+400**2), 600 if k == 2 else -600, 400, 0]
        self.run["events"][1]["clusters"][-1]["hit"][0] += 9000
        report = self.read()
        self.assertEqual(report["tag_counts"], {"double_tag": 5})
        self.assertEqual(report["trials"]["33-left"]["photon_status"], "ambiguous")
        self.assertEqual(report["trials"]["33-right"]["photon_status"], "unassigned")

    def test_tag_ignores_input_order_and_forbids_output_fields(self):
        before = tag.freeze(self.run, "dummy")
        for event in self.run["events"]:
            event["mask"] = 8 - event["mask"]
            event["tracks"].reverse()
            event["clusters"].reverse()
        self.assertEqual(before, tag.freeze(self.run, "dummy"))
        self.run["events"][0]["expected_recoil"] = 1
        with self.assertRaises(ValueError):
            tag.freeze(self.run, "dummy")

    def test_cli_commits_whole_sample_before_readout(self):
        script = ROOT / "closure/candidates/etaprime_double_tag.py"
        with TemporaryDirectory() as d:
            raw, manifest, aux, out = [Path(d)/name for name in ("raw", "tags", "aux", "out")]
            raw.write_text(json.dumps(self.run))
            digest = subprocess.check_output([sys.executable, script, "tag", raw, manifest],
                                             text=True).strip()
            aux.write_text(json.dumps(self.aux))
            cmd = [sys.executable, script, "readout", raw, manifest, aux, out, "--tag-sha256", digest]
            subprocess.run(cmd, check=True, capture_output=True)
            self.assertEqual(json.loads(out.read_text())["tag_sha256"], digest)
            out.unlink()
            for file in (raw, manifest):
                with self.subTest(file=file):
                    original = file.read_bytes()
                    file.write_bytes(original + b" ")
                    self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
                    self.assertFalse(out.exists())
                    file.write_bytes(original)
            aux_data = json.loads(aux.read_text())
            aux_data["origin"] = "detector"
            aux.write_text(json.dumps(aux_data))
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
