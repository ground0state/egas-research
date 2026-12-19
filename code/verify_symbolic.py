"""Recheck exact symbolic identities against stored JSON; no finite random hash tests."""
import json
from pathlib import Path
from egas_w_ghz_extension import symbolic_detector
from egas_four_body_extension import chart_tests, polynomial_projectors, numeric_bounds

root=Path(__file__).resolve().parents[1]
def canonical(x):
    return json.loads(json.dumps(x))
with (root/'results/egas_w_ghz_extension.json').open() as f:
    w3=json.load(f)
assert canonical(symbolic_detector())==w3['symbolic']
print('GHZ coefficient Gram, norms, rank and examples: match')
with (root/'results/egas_four_body_extension.json').open() as f:
    w4=json.load(f)
assert canonical(chart_tests())==w4['chart']
assert canonical(polynomial_projectors())==w4['projectors']
print('W4 chart and Riesz projector identities: match')
print('W4 numerical bound checks:',numeric_bounds())
print('Passed; use verify_bound_intervals.py for exact bounds.')
