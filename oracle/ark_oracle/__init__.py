"""ARK oracle: the CPU reference implementation of the ARK spec (see config.SPEC_VERSION).

Numba's on-disk cache does not notice when a *dependency* module changes (e.g. a
constant index in config.py), which can silently run stale machine code. We
therefore key the cache directory on a hash of this package's source files.
This must run before numba is imported.
"""
import hashlib as _hashlib
import os as _os
import pathlib as _pathlib

_here = _pathlib.Path(__file__).resolve().parent
_h = _hashlib.sha1()
for _p in sorted(_here.glob("*.py")):
    _h.update(_p.name.encode())
    _h.update(_p.read_bytes())
SOURCE_HASH = _h.hexdigest()[:12]
CACHE_DIR = str(_here.parent / ".numba_cache" / SOURCE_HASH)
_os.environ["NUMBA_CACHE_DIR"] = CACHE_DIR
# If numba was imported before us, its config is already loaded: patch it too
# (the cache locator reads config.CACHE_DIR when our functions are decorated).
import sys as _sys
if "numba" in _sys.modules:
    import numba as _numba
    _numba.config.CACHE_DIR = CACHE_DIR
