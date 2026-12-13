"""Numerical controls for the missing-vertex gap in Section 7."""
from pathlib import Path
import csv
from functools import lru_cache
import mpmath as mp


@lru_cache(None)
def regular(k):
    def term(j):
        t = mp.mpf(j)/k
        entropy = -t*mp.log(t,2)-(1-t)*mp.log(1-t,2)
        return entropy*mp.sin(mp.pi*t)
    return mp.pi * mp.tan(mp.pi/(2*k)) * mp.fsum(term(j) for j in range(1,k))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    mp.mp.dps = 65
    with (Path(__file__).parent / "data/polygons.csv").open(newline="") as stream:
        samples = [row for row in csv.DictReader(stream) if row["family"] == "padded"]
    assert samples
    for row in samples:
        k = int(row["budget"])
        assert int(row["vertices"]) == k-1
        assert abs(regular(k-1)-mp.mpf(row["N"])) < mp.mpf("1e-46")
        assert abs(regular(k)-mp.mpf(row["N_regular"])) < mp.mpf("1e-46")
    print("Line-mass comparisons:",len(samples))
    c = mp.si(mp.pi)*mp.pi**2/(6*mp.log(2))
    print("Predicted limit:",mp.nstr(c,16))
    print("h k scaled_gap relative_error")
    for h in (1,2,4,8):
        errors = []
        for k in (32,64,128,256,512,1024):
            gap = (regular(k-h)-regular(k))*k**3/h
            error = abs(gap/c-1)
            assert gap > 0
            errors.append(error)
            print(h,k,mp.nstr(gap,16),mp.nstr(error,10))
        assert errors[-1] < errors[0] and errors[-1] < mp.mpf("0.02")
    print("Finite diagnostics only. No threshold for optimality is inferred.")


if __name__ == "__main__":
    main()
