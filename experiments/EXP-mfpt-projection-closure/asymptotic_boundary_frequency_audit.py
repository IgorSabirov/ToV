"""Load the hash-pinned, gzip-compressed source payload beside this module.

Recover readable source with:
python -c "import gzip,pathlib; p=pathlib.Path('asymptotic_boundary_frequency_audit.source.gz'); pathlib.Path('asymptotic_boundary_frequency_audit.readable.py').write_bytes(gzip.decompress(p.read_bytes()))"
"""
from gzip import decompress as _decompress
from hashlib import sha256 as _sha256
from pathlib import Path as _Path

_payload = _Path(__file__).with_name("asymptotic_boundary_frequency_audit.source.gz")
_payload_bytes = _payload.read_bytes()
if _sha256(_payload_bytes).hexdigest() != "13ee4249c389b237a7095956df67f58cb59d9079efb05b49d4f4e1fd62b94f3f":
    raise ImportError("Audit source payload SHA-256 mismatch")
_source = _decompress(_payload_bytes)
if _sha256(_source).hexdigest() != "f696bc555796a4d076f160d1bfa667fc121947b873242e68c385adf0a2cbd78e":
    raise ImportError("Audit source SHA-256 mismatch")
exec(compile(_source, str(_payload), "exec"), globals())
