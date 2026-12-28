"""Regression test. Perturb a coefficient of the weight of the middle triangle."""
import contextlib, io
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions.")
source=Path('jets.py').read_text(encoding="utf-8")
hook="    N=d+4\n    V=calc(9)"
assert source.count(hook)==1
for k in (None,16,17):
    altered=source if k is None else source.replace(hook, f"    params[4][{k}]=int(params[4][{k}])+1\n"+hook)
    scope={}
    exec(compile(altered,"test_jets","exec"),scope)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            scope['main'](0,18,6,1)
    except AssertionError as err:
        assert k is not None
        ln=err.__traceback__.tb_next.tb_lineno
        assert 'l*F==zero' in altered.splitlines()[ln-1]
        print('Adjusted heights detect the perturbation at degree',k)
    else:
        assert k is None
        print('Original coefficients accepted')
