"""Reuse audited reconstruction, with new outputs and explicit terrace context."""
from pathlib import Path
import importlib.util,sys
ROOT=Path(__file__).resolve().parent
path=ROOT.parent/'flights_0041_0043/analyze.py'
spec=importlib.util.spec_from_file_location('raw_flight_analysis',path)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.ROOT=ROOT
m.CONFIRMATION='User confirmed3December2026: Flight48/49 hardware, sensor and placement unchanged; flights from terrace. Lidar clearance is to surface below, not street-level AGL.'
m.selfcheck();m.summarize(int(sys.argv[1]))
