"""Test a gradient sign, loop exhaustion, a rare contact and a false product."""
if not __debug__:
    raise RuntimeError("Enable assertions.")
from unittest.mock import patch
import jets
from verifier import prepare, ORDRES, PENT, AngularFailure


def check(p):
    # First verify the unaltered equations to the same precision.
    d = 8
    prepare(p, d)
    try:
        prepare(p, d, area_sign=-1)
    except AngularFailure as exc:
        assert exc.args[0] == p
        print("Rank", p, "reversed area gradient detected")
    else:
        raise AssertionError("Reversing the area gradient went undetected")

    # Limit only the outer closure iteration in jets.val to a single
    # pass. At d=8 its normal loop bound is 6. The multiplicities of
    # individual letters and the number of singletons are at most 5.
    mot = ORDRES[p]
    m, n, q = (mot.count(x) for x in '12*')
    params, _ = jets.main(q, d, m, n, PENT[p])
    pre = jets.parameters(params, q, m)
    assert jets.N == d and d // 2 + 2 == 6 and max(m, n, q) < 6
    seen = []

    def shortened_range(*args):
        if args == (6,):
            seen.append(True)
            return range(1)
        return range(*args)

    with patch.object(jets, "range", shortened_range, create=True):
        try:
            jets.val(params, q, 0, m, n, pre)
        except ArithmeticError as exc:
            assert seen == [True]
            assert str(exc) == "Closure iteration exhausted without convergence"
            print("Rank", p, "premature termination detected")
        else:
            raise AssertionError("Exhausted loop was not detected")


def omit_singleton():
    # The all-A word is the only contact of profile 8 at rank 25.
    # This control only reports detected pivots. The upper bound
    # after deleting that contact follows from profile interpolation.
    _, _, data, rows, _ = prepare(25, 16)
    assert [h for j, h, *_ in data if j == 8] == [(1,)*8]
    keep = [r for (j, *_), r in zip(data, rows) if j != 8]
    assert len(keep) == 115
    full = jets.rank(rows, 16, 87)
    reduced = jets.rank(keep, 16, 87)
    assert (full[-1], reduced[-1]) == (87, 86)
    print("Rank 25 invariant pivots with and without profile 8", full[-1], reduced[-1])

    # The first column is identically 1. Adding 1 to entry (0,0) in
    # the last coefficient of C must therefore spoil degree h of A C.
    import products
    import numpy as np
    with np.load(products.FILE, allow_pickle=False) as archive:
        idx = archive["25_inv_rows"]
        C = archive["25_inv_C"].copy()
    h = products.check(rows, 16, 87, idx, C)
    C[h, 0, 0] = (int(C[h, 0, 0]) + 1) % products.PRIME
    try:
        products.check(rows, 16, 87, idx, C)
    except AssertionError as exc:
        assert exc.args == (h,)
        print("Rank 25 altered product rejected at degree", h)
    else:
        raise AssertionError("Corruption of a product went undetected")


if __name__ == "__main__":
    for p in sorted(ORDRES):
        check(p)
    omit_singleton()
