"""Reuse the audited raw reconstruction without changing earlier flight outputs."""
from pathlib import Path
import importlib.util,sys
ROOT=Path(__file__).resolve().parent
p=ROOT.parent/'flights_0041_0043/analyze.py'
s=importlib.util.spec_from_file_location('raw_flight_analysis',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
m.ROOT=ROOT
n=int(sys.argv[1])
m.CONFIRMATION=('Hardware unchanged assumed for Flight46 from the same collection; explicit user confirmation covered44,45,47.' if n==46 else 'User confirmed3December2026: hardware unchanged from41–43; Flight47 was props-on with manoeuvres.')
m.selfcheck();m.summarize(n)
