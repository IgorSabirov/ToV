"""Resolve the independently archived v0.5.1 modules by commit and byte hash."""
from pathlib import Path
import hashlib
import json
import os
import sys
from urllib.request import urlopen


def locate():
    spec=json.loads(Path(__file__).with_name("source_data.json").read_text())
    root=Path(os.environ.get("X27_DONOR","build/x27-donor")).resolve()
    for name,expected in spec["files"].items():
        path=root/name
        if not path.is_file():
            url="https://raw.githubusercontent.com/{}/{}/{}/{}".format(
                spec["repository"],spec["commit"],spec["path"],name)
            with urlopen(url,timeout=30) as response:
                content=response.read()
            if hashlib.sha256(content).hexdigest()!=expected:
                raise ValueError(f"donor hash mismatch: {name}")
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(content)
        elif hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError(f"donor hash mismatch: {name}")
    sys.path.insert(0,str(root/"src"))
