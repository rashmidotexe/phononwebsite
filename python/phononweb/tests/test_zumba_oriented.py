"""generate_zumba_oriented: ph.x data -> zumbadb/ZMO_oriented.json."""
import json
from pathlib import Path

import numpy as np
import pytest

from phononweb.scripts.generate_zumba_oriented import modes

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "zumbadb" / "ZMO_oriented.json"


@pytest.fixture(scope="module")
def d():
    raw = json.loads(DATA.read_text())
    return {
        "masses": np.array(raw["masses"]),
        "lattice": np.array(raw["lattice"]),
        "phi": np.array(raw["force_constants"]),
        "eps": np.array(raw["eps_inf"]),
        "zstar": np.array(raw["born_charges"]),
        "raman": np.array(raw["raman_tensor"]),
        "raw": raw,
    }


def test_shapes_and_sum_rules(d):
    nat = len(d["masses"])
    assert nat == 26 and d["phi"].shape == (78, 78)
    assert d["raman"].shape == (nat, 3, 3, 3)
    assert np.allclose(d["phi"], d["phi"].T)
    assert np.allclose(d["zstar"].sum(axis=0), 0, atol=1e-8)
    assert d["raw"]["atom_types"].count("O") == 16


def test_frequencies(d):
    f, _ = modes(d, None)
    assert np.all(np.abs(f[:3]) < 1.0)
    assert abs(f[3] - 60.8) < 0.3 and abs(f[-1] - 815.0) < 0.3
    fz, _ = modes(d, [0, 0, 1])
    assert fz.max() >= f.max() - 1e-6
