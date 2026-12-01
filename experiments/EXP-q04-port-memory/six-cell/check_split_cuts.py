"""Read the three executive cuts of the actual Output.step without altering its transitions."""
import json
from pathlib import Path
from unittest.mock import patch
import experiment as model

HERE = Path(__file__).resolve().parent
Output = model.Output


class Sample(Output):
    def __init__(self):
        super().__init__()
        self.q = -1
        self.frames = []

    def step(self, pulse):
        self.q += 1
        if self.q not in (17, 18, 39, 40):
            return super().step(pulse)
        parent = self.b
        old, wire = dict(self.ring)[parent], self.wire
        interact, transport = model.R.interact, model.R.transport
        cuts = {}

        def observe_i(nodes, *args):
            cuts["before_I"] = tuple(nodes)
            cuts["after_I"] = interact(nodes, *args)
            return cuts["after_I"]

        def observe_q(nodes, *args):
            assert nodes == cuts["after_I"]
            cuts["after_transport"] = transport(nodes, *args)
            return cuts["after_transport"]

        with patch.object(model.R, "interact", observe_i), patch.object(model.R, "transport", observe_q):
            result = super().step(pulse)
        split, name, _ = result
        assert list(cuts) == ["before_I", "after_I", "after_transport"]
        assert self.ring == cuts["after_transport"] and name == parent
        before, middle = dict(cuts["before_I"]), dict(cuts["after_I"])
        assert before[name] == ((old & ~1) | wire)
        if split:
            assert (old, wire, before[name]) == (2, 1, 3)
            assert name not in middle
            assert middle[model.R.left(name)] == 1 and middle[model.R.right(name)] == 2
        self.frames.append(dict(cycle=self.q, port_before_exchange=name, word_before_exchange=old,
                                bit_delivered=wire, bit_queued=pulse, split_in_I=split, cuts=cuts))
        return result


def main():
    cases = json.loads((HERE / "cases.json").read_text())
    full = omissions = 0
    for case in cases:
        ids = [hit[1] for hit in case["hits"]]
        if case["omitted"]:
            assert not case["output"] and not case["named_splits"]
            omissions += 1
        else:
            assert sorted(ids) == list(range(6))
            q = case["hits"][5][0]
            assert case["output"] == [q] and [t for t, _ in case["named_splits"]] == [q+1]
            full += 1
    assert (full, omissions) == (192, 576)

    detailed = []
    for mask, missing, target, parent in [("111111", [], 17, ("atom",10001)),
                                          ("011111", [], 39, ("atom",10000)),
                                          ("011111", [0], None, None)]:
        case = next(row for row in cases if (row["gap"],row["mask"],row["omitted"]) == (2,mask,missing))
        for connected in (True, False):
            recorder = Sample()
            with patch.object(model, "Output", return_value=recorder):
                observed = model.run(case, output_connected=connected, stop=46)
            assert observed["output"] == ([] if target is None else [target])
            assert observed["named_splits"] == ([[target+1,parent]] if target is not None and connected else [])
            if target is not None:
                frames = {row["cycle"]:row for row in recorder.frames}
                assert frames[target]["bit_queued"] == int(connected) and frames[target]["bit_delivered"] == 0
                assert frames[target+1]["split_in_I"] == connected
            detailed.append(dict(mask=mask, omitted=missing, output_wire_connected=connected,
                                 mouth_pulses=observed["output"], named_splits=observed["named_splits"],
                                 frames=recorder.frames))
    return dict(full_histories=full, histories_with_omission=omissions, preparations=detailed)


if __name__ == "__main__":
    print(json.dumps(main(), ensure_ascii=False, indent=2))
