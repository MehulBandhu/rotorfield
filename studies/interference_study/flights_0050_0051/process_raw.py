"""Common audited pair reconstruction and telemetry; outputs only in this new study."""
from pathlib import Path
import importlib.util,sys
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('raw_new_flights',ROOT.parent/'flights_0041_0043/analyze.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.ROOT=ROOT
m.CONFIRMATION='5December2026: user confirmed50/51 sensors, boom, battery and wiring unchanged, same house terrace as48/49. Reconstruction-stage field is38-only; final analysis applies frozen47-only calibration separately.'
m.selfcheck();m.summarize(int(sys.argv[1]))
