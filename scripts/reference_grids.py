"""The compact form of the committed gridded references (reference/earth/grids/*.npz,
written by scripts/build_reference.py) and of the prescribed sea
(reference/earth/prescribed_sea.npz, scripts/build_prescribed_sea.py), and
its reader. Plain numpy.

Each data field is stored as int16 codes with a step and an offset of its own:
value = offset + code × step, and code −32768 is a missing value (NaN). The
values are first rounded to float32, as the earlier float grids held them (its
error is far below any step used here), then to the nearest step, so a decoded
value is within half a step of the float32 value. The offset is the multiple of
the step nearest the middle of the field's range; a field whose range does not
fit in ±32767 steps is refused. Arrays not encoded this way (a grid's `lat`,
`lon` and `land` mask) are stored as they are. The file is a plain
np.savez_compressed archive.

In the file, a field `name` comes with `name__step` and `name__offset` (0-d
float64 arrays). `load` returns every field decoded to float64 with NaN
restored, and the other arrays unchanged."""
import os

import numpy as np

MISSING = -32768
LIMIT = 32767
META = ("__step", "__offset")


def encode(name, values, step):
    """The arrays to save for one field: {name: codes, name__step, name__offset}."""
    x = np.asarray(values, dtype=np.float32).astype(np.float64)
    ok = np.isfinite(x)
    if not ok.any():
        raise SystemExit(f"{name}: no finite values")
    lo, hi = float(x[ok].min()), float(x[ok].max())
    offset = step * round((lo + hi) / 2 / step)
    q = np.round((np.where(ok, x, offset) - offset) / step)
    if q.min() < -LIMIT or q.max() > LIMIT:
        raise SystemExit(f"{name}: values {lo:g} … {hi:g} do not fit 16 bits at a step of {step:g}")
    codes = np.where(ok, q, MISSING).astype(np.int16)
    err = np.abs(offset + codes[ok].astype(np.float64) * step - x[ok]).max()
    if not err <= step / 2 * (1 + 1e-9):
        raise SystemExit(f"{name}: quantisation error {err:g} over half a step ({step:g})")
    return {name: codes, f"{name}__step": np.float64(step), f"{name}__offset": np.float64(offset)}


def decode(arrays, name):
    """One field of a loaded file as float64, NaN where missing."""
    codes = arrays[name]
    values = arrays[f"{name}__offset"] + codes.astype(np.float64) * arrays[f"{name}__step"]
    return np.where(codes == MISSING, np.nan, values)


def save(path, plain, fields):
    """Write a compact file: `plain` {name: array} stored as given, `fields`
    {name: (values, step)} encoded. Written to a temporary name and renamed
    into place, so a reader never sees half a file."""
    out = dict(plain)
    for name, (values, step) in fields.items():
        out.update(encode(name, values, step))
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, **out)
    os.replace(tmp, path)


def load(path):
    """A compact file as {name: array}: fields decoded, other arrays as stored."""
    with np.load(path) as f:
        arrays = {k: f[k] for k in f.files}
    fields = [k for k in arrays if f"{k}__step" in arrays]
    out = {k: v for k, v in arrays.items() if not k.endswith(META) and k not in fields}
    out.update({k: decode(arrays, k) for k in fields})
    return out
