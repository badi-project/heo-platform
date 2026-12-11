"""Run with requirements-train. Test data isolation on the actual repository."""
import numpy as np
import retro_discovery as rd
from unittest.mock import patch
from physical_descriptors import extra_features


def main():
    rows = rd.tm.load_rows()
    clean = rd.load(extra_features)
    poisoned = [dict(r, frac="future measurement unavailable", cations="hidden")
                if int(r["year"]) > rd.CUT else r for r in rows]
    with patch.object(rd.tm, "load_rows", return_value=poisoned):
        other = rd.load(extra_features)
    assert clean[:2] == other[:2]
    np.testing.assert_array_equal(clean[2], other[2])
    assert rd.recall_top(np.array([1, 0, 0, 0]), np.ones(4)) == 0.25
    assert rd.recall_top(np.array([0, 0, 0, 1]), np.ones(4)) == 0.25
    print("Chronologie et ex aequo contrôlés")


if __name__ == "__main__":
    main()
