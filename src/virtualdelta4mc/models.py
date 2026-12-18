from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
import json


@dataclass
class GridGeometry:
    """Regular 3-D grid in DICOM patient LPS coordinates.

    Array storage is (z, y, x), while size/spacing/origin are (x, y, z).
    Direction is a flattened 3x3 matrix whose columns are voxel axes in LPS.
    Origin is the centre of voxel (0, 0, 0).
    """

    size_xyz: tuple[int, int, int]
    spacing_xyz_mm: tuple[float, float, float]
    origin_lps_mm: tuple[float, float, float]
    direction: tuple[float, ...] = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    frame_of_reference_uid: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "GridGeometry":
        value = dict(value)
        for key in ("size_xyz", "spacing_xyz_mm", "origin_lps_mm", "direction"):
            value[key] = tuple(value[key])
        return cls(**value)


@dataclass
class BeamSummary:
    number: int
    name: str
    radiation_type: str
    beam_type: str
    treatment_delivery_type: str
    machine_name: str
    sad_mm: float
    control_points: int
    beam_meterset_mu: float
    final_cumulative_weight: float
    isocenter_lps_mm: tuple[float, float, float]
    gantry_start_deg: float
    gantry_stop_deg: float
    collimator_deg: float
    couch_deg: float
    mlc_leaf_pairs: int


@dataclass
class PlanSummary:
    label: str
    sop_instance_uid: str
    frame_of_reference_uid: str | None
    patient_id: str
    beams: list[BeamSummary] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def total_mu(self) -> float:
        return float(sum(b.beam_meterset_mu for b in self.beams))

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class JobConfig:
    ct_directory: str
    rtplan_path: str
    output_directory: str
    machine_model_path: str
    reference_rtdose_path: str | None = None
    histories: int = 10_000_000
    threads: int = 1
    random_seed: int = 12345678
    beam_numbers: list[int] | None = None
    gamma_dose_percent: float = 3.0
    gamma_distance_mm: float = 2.0
    gamma_threshold_percent: float = 10.0
    gamma_local: bool = False
    max_gamma: float = 2.0
    interpolation_fraction: int = 10
    absolute_scale_override: float | None = None
    phantom_isocenter_lps_mm: tuple[float, float, float] | None = None
    phantom_rtstruct_path: str | None = None
    mode: str = "phantom"
    patient_rtstruct_path: str | None = None
    ct_calibration_path: str | None = None
    reference_dose_medium: str | None = None

    def save(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(asdict(self), indent=2), encoding="utf-8")

    @classmethod
    def load(cls, path: str | Path) -> "JobConfig":
        value = json.loads(Path(path).read_text(encoding="utf-8"))
        if value.get("phantom_isocenter_lps_mm") is not None:
            value["phantom_isocenter_lps_mm"] = tuple(float(x) for x in value["phantom_isocenter_lps_mm"])
        return cls(**value)

