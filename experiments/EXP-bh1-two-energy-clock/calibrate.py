"""One large-hole calibration. No held-out record is generated here."""
import json
from pathlib import Path

from predict import forecast
from receiver import record

if __name__ == '__main__':
    cfg = json.loads(Path(__file__).with_name('setup.json').read_text())
    pilot = record(cfg['horizon_radii']['large'],cfg['primary_outer'],
                   cfg['probe_energy'],cfg['coupling'],2048,crossings=2)
    print(json.dumps(forecast(cfg,pilot['stamps']),indent=2))
