"""Portable supervisor results. The CSV table and HDF5 arrays use the same axes."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

SCHEMA = "ssafpga.result.v1"
HEADER = ["time", "output", "statistic", "estimate", "standard_error", "unit"]


def _h5():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("install ssafpga[hdf5] to read or write HDF5") from exc
    return h5py


def _format(path):
    if path.suffix.lower() == ".csv":
        return "csv"
    if path.suffix.lower() in (".h5", ".hdf5"):
        return "hdf5"
    raise ValueError("use .csv, .h5 or .hdf5 for a portable result")


def _axes(d):
    times, outputs, names = d["times"], d["species"], d["statistics"]
    if not times or not outputs or not names or len(set(names)) != len(names):
        raise ValueError("missing or invalid result axes")
    units = d["provenance"]["units"]
    if len(units) != len(outputs):
        raise ValueError("unit count differs from output count")
    for t in times:
        for x, unit in zip(outputs, units):
            for s in names:
                u = "1" if s in ("skew", "exkurt") else "count^2" if s == "var" and unit == "count" else unit
                yield t, x, s, u


def save_result(result, path):
    """Write one self-contained file, preserving the entire execution record."""
    path = Path(path)
    fmt = _format(path)
    if not result.n or not result.stats:
        raise ValueError("portable results require a completed ensemble")
    d = result.to_json()
    stats, se = d.pop("stats"), d.pop("se")
    d.update(schema=SCHEMA, statistics=list(stats))
    d["provenance"] = dict(d["provenance"])
    d["provenance"].setdefault("units", ["unspecified"] * len(d["species"]))
    d["provenance"].setdefault("time_unit", "model time")
    meta = json.dumps(d, separators=(",", ":"), default=float)
    shape = len(d["times"]), len(d["species"]), len(stats)

    def array(data):
        return np.stack([data[s] for s in stats], axis=-1).reshape(shape)

    a, b = array(stats), array(se)
    if fmt == "csv":
        with path.open("w", encoding="utf-8", newline="") as f:
            f.write("# " + meta + "\n")
            out = csv.writer(f)
            out.writerow(HEADER)
            for (t, x, s, u), v, err in zip(_axes(d), a.flat, b.flat, strict=True):
                out.writerow([t, x, s, float(v), float(err), u])
    else:
        h5 = _h5()
        with h5.File(path, "w") as f:
            f["metadata"] = meta
            f["time"] = np.asarray(d["times"], dtype=float)
            f["time"].attrs["unit"] = d["provenance"]["time_unit"]
            for key, labels in (("output", d["species"]), ("statistic", list(stats)),
                                ("output_unit", d["provenance"]["units"])):
                f.create_dataset(key, data=labels, dtype=h5.string_dtype())
            for key, data in (("estimate", a), ("standard_error", b)):
                ds = f.create_dataset(key, data=data, compression="gzip")
                for j, label in enumerate(("time", "output", "statistic")):
                    ds.dims[j].label = label
    return path


def _metadata(raw):
    d = json.loads(raw)
    if d.pop("schema", None) != SCHEMA:
        raise ValueError("unsupported result schema")
    return d


def load_result(path):
    """Rebuild a Result from its portable representation without running a solver."""
    from .supervise import Plan, Result

    path = Path(path)
    if _format(path) == "csv":
        with path.open(encoding="utf-8", newline="") as f:
            d = _metadata(f.readline().removeprefix("# "))
            rows = csv.reader(f)
            if next(rows, None) != HEADER:
                raise ValueError("invalid result CSV header")
            shape = len(d["times"]), len(d["species"]), len(d["statistics"])
            a, b = np.empty(shape), np.empty(shape)
            for i, ((t, x, s, u), row) in enumerate(zip(_axes(d), rows, strict=True)):
                if len(row) != 6 or (float(row[0]), row[1], row[2], row[5]) != (t, x, s, u):
                    raise ValueError(f"unexpected result CSV row {i + 1}")
                a.flat[i], b.flat[i] = float(row[3]), float(row[4])
    else:
        with _h5().File(path, "r") as f:
            d = _metadata(f["metadata"][()])
            labels = d["times"], d["species"], d["statistics"]
            shape = tuple(map(len, labels))
            if (f["time"][:].tolist() != labels[0] or f["output"].asstr()[:].tolist() != labels[1]
                    or f["statistic"].asstr()[:].tolist() != labels[2]
                    or f["output_unit"].asstr()[:].tolist() != d["provenance"]["units"]
                    or f["time"].attrs["unit"] != d["provenance"]["time_unit"]
                    or f["estimate"].shape != shape or f["standard_error"].shape != shape):
                raise ValueError("HDF5 result axes disagree with metadata")
            a, b = f["estimate"][:], f["standard_error"][:]
    names = d.pop("statistics")
    d.update(plan=Plan(**d["plan"]), alternatives=[Plan(**p) for p in d["alternatives"]],
             stats={s: a[:, :, j].ravel() for j, s in enumerate(names)},
             se={s: b[:, :, j].ravel() for j, s in enumerate(names)})
    return Result(**d)
