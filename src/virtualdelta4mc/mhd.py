from __future__ import annotations

from pathlib import Path
import numpy as np


_DTYPES = {
    "MET_FLOAT": np.dtype("<f4"),
    "MET_DOUBLE": np.dtype("<f8"),
    "MET_SHORT": np.dtype("<i2"),
    "MET_USHORT": np.dtype("<u2"),
    "MET_INT": np.dtype("<i4"),
    "MET_UINT": np.dtype("<u4"),
}


def read_mhd(path: str | Path) -> tuple[np.ndarray, dict[str, str]]:
    path = Path(path)
    meta: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            meta[key.strip()] = value.strip()
    dims = tuple(int(v) for v in meta["DimSize"].split())
    dtype = _DTYPES.get(meta.get("ElementType", ""))
    if dtype is None:
        raise ValueError(f"Unsupported MHD ElementType: {meta.get('ElementType')}")
    if meta.get("BinaryDataByteOrderMSB", "False").lower() == "true":
        dtype = dtype.newbyteorder(">")
    raw_path = path.parent / meta["ElementDataFile"]
    arr = np.fromfile(raw_path, dtype=dtype)
    if arr.size != int(np.prod(dims)):
        raise ValueError(f"MHD raw size mismatch: expected {np.prod(dims)}, got {arr.size}")
    return arr.reshape((dims[2], dims[1], dims[0])), meta


def write_mhd(path: str | Path, array_zyx: np.ndarray, spacing_xyz_mm, origin_xyz_mm=(0, 0, 0),
              direction=(1, 0, 0, 0, 1, 0, 0, 0, 1)) -> None:
    path = Path(path)
    raw = path.with_suffix(".raw")
    arr = np.asarray(array_zyx, dtype="<f4")
    arr.tofile(raw)
    z, y, x = arr.shape
    text = "\n".join([
        "ObjectType = Image",
        "NDims = 3",
        "BinaryData = True",
        "BinaryDataByteOrderMSB = False",
        "CompressedData = False",
        f"TransformMatrix = {' '.join(str(v) for v in np.asarray(direction, dtype=float).reshape(3, 3).T.ravel())}",
        f"Offset = {' '.join(str(float(v)) for v in origin_xyz_mm)}",
        f"ElementSpacing = {' '.join(str(float(v)) for v in spacing_xyz_mm)}",
        f"DimSize = {x} {y} {z}",
        "ElementType = MET_FLOAT",
        f"ElementDataFile = {raw.name}",
        "",
    ])
    path.write_text(text, encoding="utf-8")

