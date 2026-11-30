"""Two timed losses while running the original H2 operations and fresh-task probes."""
import importlib.util
import sys
from itertools import product
from pathlib import Path
from unittest.mock import patch

source = Path(__file__).resolve().parents[1] / "EXP-x27-successor-readiness/model.py"
spec = importlib.util.spec_from_file_location("u010_a0_model", source)
u = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = u
spec.loader.exec_module(u)

MODES = ("stock", "before_W", "after_W", "after_W_disabled", "after_W_removed", "before_W_import")
STOCK = {"none": (9, 2), "D_F8": (8, 2), "D_F7": (7, 2), "D_P1": (9, 1)}


class TimedLoss(u.World):
    def __init__(self, case, mode):
        super().__init__(case)
        self.mode = mode
        self.early_loss = []

    def remove(self, tick, ids):
        before = self.ledger()
        self.move(ids, "D", "retired")
        self.waste += len(ids)
        self.early_loss.extend(ids)
        self.event(tick, "loss", removed=ids, before=before, source_on=self.source_on)
        assert not self.source_on

    def make(self, t, owner, role, slot, operator, trigger):
        if owner == "D":
            early = self.mode.startswith("before_W") and t == 9
            late = self.mode.startswith("after_W") and t == 10
            if early or late:
                ids = ["C.1.W", "C.1.R"]
                if self.mode == "after_W_removed":
                    ids.append("D.1.W")
                self.remove(t, ids)
                if self.mode == "after_W_disabled":
                    self.disabled.add("D.1.W")
                    self.event(t, "disable", tool="D.1.W")
                if self.mode == "before_W_import":
                    before = self.ledger()
                    self.f["D"] += 1
                    self.p["D"] += 1
                    self.base_f += 1
                    self.base_m += 1
                    self.event(t, "external_inflow", before=before, fuel=1, precursor=1)
            operator = self.find(owner, "W", "initial") or self.find(owner, "W", slot)
        return super().make(t, owner, role, slot, operator, trigger)

    def retire(self):
        if not self.early_loss:
            return super().retire()
        ids = [k for k, t in self.tools.items() if t[2] == "initial" and t[0] != "retired"]
        for k in ids:
            self.move([k], self.tools[k][0], "retired")
        self.waste += len(ids)
        self.event(13, "retire", retired=ids)


def run(emit, pilot):
    scores = {}
    preparations = futures = lineage = 0
    representative = None
    words = ("01",) if pilot else u.WORDS
    for mode, fault, memory, word in product(MODES, STOCK, ("original", "flip"), words):
        case = u.Case("H2", word, memory=memory, residual="absent", fault=fault)
        with patch.object(u, "World", lambda c: TimedLoss(c, mode)):
            parent = u.prepare(case)
        if mode == "stock":
            assert parent.log == u.prepare(case).log
        slot = (word.count("1") % 2) ^ (memory == "flip")
        first = next(row for row in parent.log if row["op"] == "action")
        assert first["out"] == slot
        f, p = STOCK[fault]
        births = [e for e in parent.log if e["op"] == "make" and "born" in e]
        by_id = {e["born"]: e for e in births}
        if mode == "after_W" and p == 2:
            writer, reader = by_id["D.1.W"], by_id["D.1.R"]
            assert writer["used"] == "C.1.W" and writer["t"] == 9
            assert reader["used"] == "D.1.W" and reader["t"] == 10
            assert writer["inputs"] == reader["inputs"] == ["D.F", "D.P"]
            assert reader["trigger"] == writer["trigger"] == first["id"]
            assert all("C.1."+r in parent.early_loss for r in ("W","R"))
            assert parent.log.index(writer) < next(i for i,e in enumerate(parent.log) if e["op"]=="loss") < parent.log.index(reader)
            lineage += 1
        if mode.startswith("before_W"):
            assert "D.1.W" not in by_id and "D.1.R" not in by_id
        if mode in ("after_W_removed", "after_W_disabled"):
            assert "D.1.R" not in by_id
        if mode != "stock":
            assert parent.first_failure is None or parent.first_failure[1] in ("no_manipulator", "no_precursor")
        assert all(t[2] != "initial" or t[0] == "retired" for t in parent.tools.values())
        results = {}
        key = (mode, f, p)
        row = scores.setdefault(key, dict(preparations=0, nominal=0, robust=0))
        row["preparations"] += 1
        prefix = [mode, fault, memory, word]
        emit({"type":"U010_preparation", "key":prefix, "trace":parent.log, "live_tools":
              {k:t for k,t in parent.tools.items() if t[0] != "retired"}, "disabled":sorted(parent.disabled)})
        for address, fresh, loss in product((0,1), u.WORDS, (0,1)):
            w = u.probe(parent, address, fresh, loss)
            action = w.log[-1]
            ok = action.get("out") == fresh.count("1") % 2
            if ok:
                assert action["used"] == "D.1.W" and w.log[-2]["used"] == "D.1.R"
                assert w.log[1]["used"] == "D.1.W" and w.log[-2]["record"]["bits"] == fresh
            expected = mode in ("stock","after_W") and address == slot and p == 2 and f >= 8+loss
            assert ok == expected, (prefix, address, fresh, loss, w.log)
            results[address,fresh,loss] = ok
            emit({"type":"U010_probe","key":prefix+[address,fresh,loss],"trace":w.log})
            futures += 1
        nominal = all(results[slot,w,0] for w in u.WORDS)
        robust = all(results[slot,w,l] for w,l in product(u.WORDS,(0,1)))
        row["nominal"] += nominal
        row["robust"] += robust
        if (mode,fault,memory,word)==("after_W","none","original","01"):
            representative = {e["op"]+"_"+str(e["t"]):e for e in parent.log if e["t"] in (5,8,9,10,13)}
        preparations += 1
    return dict(preparations=preparations, futures=futures, verified_new_pairs_after_loss=lineage,
                scores=[dict(mode=m, fuel=f, precursors=p, **v) for (m,f,p),v in scores.items()],
                example=representative)
