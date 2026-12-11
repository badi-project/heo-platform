import sys
from pathlib import Path
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import microwave


def test_minima_not_band_or_magnetism():
    assert len(list(microwave.select())) == 3
    assert not list(microwave.select(temperature=300))
    assert not list(microwave.select(max_mm=8))
    assert not list(microwave.select(low=10,high=12))
    cu, = microwave.select(low=13,high=14,max_mm=9.1)
    assert cu['sample']=='HEO-Cu' and cu['EAB_GHz']==7.5 and cu['temp_K'] is None
    for args in [dict(low=9,high=5),dict(max_mm=0),dict(temperature=float('nan'))]:
        with pytest.raises(ValueError):
            list(microwave.select(**args))
