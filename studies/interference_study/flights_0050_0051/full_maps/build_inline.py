"""Inject recorded numeric observations into a literal inline template."""
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
DEST=ROOT/'results'/'flight-magnetic-maps.html'
template=(ROOT/'interactive-template.html').read_text();payload=(ROOT/'results/map_data.json').read_text()
json.loads(payload);assert template.count('__FLIGHT_DATA__')==1
fragment=template.replace('__FLIGHT_DATA__',payload)
assert len(fragment.encode())<1_000_000 and '<!doctype' not in fragment.lower() and '<html' not in fragment.lower()
assert '\\"' not in fragment and '__FLIGHT_DATA__' not in fragment
DEST.write_text(fragment)
print(str(DEST),len(fragment.encode()))
