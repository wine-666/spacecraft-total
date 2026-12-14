"""Check the published cruise table using only Python's standard library."""
import csv
from datetime import datetime
from pathlib import Path
from math import isclose

root = Path(__file__).resolve().parent / "results"
def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)

cases = list(rows(root / "solutions.csv"))
assert all(row["recommended"] == "0" for row in cases)
track = list(rows(root / "R20_direct_2031_1000_01/outbound.csv"))
burn = elapsed = 0
for a, b in zip(track, track[1:]):
    dt = (datetime.fromisoformat(b["epoch_tdb"]) - datetime.fromisoformat(a["epoch_tdb"])).total_seconds()
    assert 0 <= dt <= (60.001 if elapsed < 15*86400-0.001 else 86400.001)
    elapsed += dt
    power = float(a["p_engine_w"])
    assert power in (0, 2500)
    if power:
        assert float(a["p_gen_w"]) >= 3045
        burn += dt
used = float(track[0]["mass_kg"]) - float(track[-1]["mass_kg"])
assert isclose(used, burn*0.15/(1800*9.80665), abs_tol=0.0001)
assert abs(elapsed/86400 - 1000) < 1e-6 and burn/elapsed <= 0.85
assert 545.336021-used >= 15
print(f"{len(cases)} cases, {len(track)} rows, {elapsed/86400:.3f} days, burn {burn/86400:.3f} days, Xe {used:.6f} kg")
