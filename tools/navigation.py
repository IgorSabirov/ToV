"""Build catalog/index.json from registered IDs and explicit references. Run at the repository root."""
import json
from urllib.parse import quote
from pathlib import Path

import yaml


INDEX = Path("catalog/index.json")


def load(path):
    return json.loads(Path(path).read_bytes())


def build_index():
    records = {}

    def add(ident, path, **fields):
        if ident in records:
            raise ValueError(f"Duplicate navigation ID: {ident}")
        records[ident] = {"path": str(path), **fields}

    for row in load("catalog/questions.json")["questions"]:
        add(row["id"], row["file"], status_record="catalog/questions.json")
    for row in load("architecture/program.json")["clusters"]:
        add(row["id"], "architecture/program.json")
    closure = load("closure/Q10.json")
    add(closure["id"], "closure/README.md", status_record="closure/Q10.json",
        inventory_questions=sorted(closure["inputs"].keys() | closure["outputs"].keys()))

    for row in load("architecture/interfaces.json"):
        add(row["id"], "architecture/interfaces.json", endpoints=[row["source"], row["target"]],
            sources=sorted({item["source"] for item in row["evidence"]}))
    for row in load("hypotheses/index.json"):
        add(row["id"], "hypotheses/index.json", endpoints=[row["source"], row["target"]])

    allocations = {row["source"]: row for row in load("catalog/intake.json")}
    for path in sorted(Path("provenance").glob("*/source.json")):
        source = load(path)
        ident = source["id"]
        donor_path = quote(source["path"])
        donor_url = f"https://github.com/{source['repository']}/blob/{source['commit']}/{donor_path}"
        add(ident, path, original=donor_url, allocation_record="catalog/intake.json",
            allocated_to=allocations[ident]["targets"])
    for path in sorted(Path("experiments").glob("*/protocol.json")):
        row = load(path)
        add(row["id"], path, questions=row["question_ids"], sources=row["sources"],
            interfaces=row["interfaces"])
    for path in sorted(Path("results").glob("*/manifest.json")):
        row = load(path)
        add(row["run_id"], path, experiment=row["experiment_id"])

    for folder, key in [("operators", "operator_id"), ("claims", "claim_id"), ("reviews", "review_id")]:
        for path in sorted((Path("catalog") / folder).glob("*")):
            if path.suffix.lower() in {".json", ".yml", ".yaml"}:
                row = yaml.safe_load(path.read_text(encoding="utf-8"))
                questions = row.get("question_ids", row.get("review_scope", {}).get("questions", []))
                add(row[key], path, questions=questions)
    for path in sorted(Path("decisions").glob("*.json")):
        row = load(path)
        add(row["id"], path, target=row["target"])

    # Only invert declared references. Sharing a cluster or source is not an edge.
    for ident, record in records.items():
        for field in ("inventory_questions", "endpoints", "sources", "allocated_to",
                      "questions", "interfaces", "experiment", "target"):
            if field not in record:
                continue
            targets = record[field]
            for target in set(targets if isinstance(targets, list) else [targets]):
                if target in records:
                    records[target].setdefault("referenced_by", []).append(ident)
    for record in records.values():
        if "referenced_by" in record:
            record["referenced_by"] = sorted(set(record["referenced_by"]))

    return {"start": "START_HERE.md", "records": dict(sorted(records.items()))}


if __name__ == "__main__":
    INDEX.write_text(json.dumps(build_index(), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
