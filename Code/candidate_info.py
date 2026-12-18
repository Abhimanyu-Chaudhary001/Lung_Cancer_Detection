"""Candidate metadata for LUNA16: is it a nodule, its centre, its diameter, and its series UID.

Joins candidates.csv (every candidate location + class label) with annotations.csv
(radiologist nodules with diameters). Standard library only.

    from candidate_info import get_candidate_info_list, get_candidate_info_dict

    infos = get_candidate_info_list()          # all 551,065 candidates, nodules first
    c = infos[0]
    c.is_nodule, c.diameter_mm, c.series_uid, c.center_xyz
    mhd_path, raw_path = get_ct_paths(c.series_uid)
"""

import csv
import functools
import math
import os
from collections import defaultdict, namedtuple
from pathlib import Path

# Folder holding annotations.csv, candidates.csv and the extracted subset0/ … subset9/ folders.
# Override with the LUNA_DATA_DIR environment variable.
DATA_DIR = Path(os.environ.get("LUNA_DATA_DIR", Path(__file__).resolve().parent.parent / "LUNA Dataset"))

CandidateInfoTuple = namedtuple(
    "CandidateInfoTuple",
    "is_nodule, diameter_mm, series_uid, center_xyz",
)
CandidateInfoTuple.__doc__ = """One candidate.

is_nodule   -- True if candidates.csv labels it class 1
diameter_mm -- diameter of the annotated nodule it falls inside, else 0.0
series_uid  -- CT scan the candidate belongs to
center_xyz  -- (x, y, z) centre in world coordinates, mm
"""


@functools.lru_cache(1)
def _mhd_paths(data_dir=DATA_DIR):
    """{series_uid: Path to its .mhd header} for every scan in the subset*/ folders."""
    return {p.stem: p for p in sorted(Path(data_dir).glob("subset*/*.mhd"))}


def get_series_on_disk(data_dir=DATA_DIR):
    """Series UIDs whose .mhd scan exists in the subset*/ folders."""
    return frozenset(_mhd_paths(data_dir))


def get_ct_paths(series_uid, data_dir=DATA_DIR):
    """(mhd_path, raw_path) of a scan. Raises FileNotFoundError if it is not on disk."""
    try:
        mhd = _mhd_paths(data_dir)[series_uid]
    except KeyError:
        raise FileNotFoundError(f"no subset*/{series_uid}.mhd under {data_dir}") from None
    return mhd, mhd.with_suffix(".raw")


@functools.lru_cache(1)
def _load_annotations(data_dir=DATA_DIR):
    """{series_uid: [(center_xyz, diameter_mm), ...]} from annotations.csv."""
    diameters = defaultdict(list)
    with open(Path(data_dir) / "annotations.csv", newline="") as f:
        for row in csv.DictReader(f):
            center = (float(row["coordX"]), float(row["coordY"]), float(row["coordZ"]))
            diameters[row["seriesuid"]].append((center, float(row["diameter_mm"])))
    return dict(diameters)


def _match_diameter(center_xyz, annotations):
    """Diameter of the closest annotated nodule whose sphere contains the point, else 0.0."""
    best_dist, best_diameter = math.inf, 0.0
    for ann_center, diameter in annotations:
        dist = math.dist(center_xyz, ann_center)
        if dist <= diameter / 2 and dist < best_dist:
            best_dist, best_diameter = dist, diameter
    return best_diameter


@functools.lru_cache(4)
def get_candidate_info_list(require_on_disk=False, data_dir=DATA_DIR):
    """All candidates as CandidateInfoTuples, sorted nodules first, largest first.

    require_on_disk -- keep only candidates whose CT scan is in the subsets you have.
    The result is cached; treat it as read-only.
    """
    annotations = _load_annotations(data_dir)
    on_disk = get_series_on_disk(data_dir) if require_on_disk else None

    infos = []
    with open(Path(data_dir) / "candidates.csv", newline="") as f:
        for row in csv.DictReader(f):
            uid = row["seriesuid"]
            if on_disk is not None and uid not in on_disk:
                continue
            center = (float(row["coordX"]), float(row["coordY"]), float(row["coordZ"]))
            infos.append(CandidateInfoTuple(
                is_nodule=bool(int(row["class"])),
                diameter_mm=_match_diameter(center, annotations.get(uid, ())),
                series_uid=uid,
                center_xyz=center,
            ))

    infos.sort(reverse=True)
    return infos


@functools.lru_cache(4)
def get_candidate_info_dict(require_on_disk=False, data_dir=DATA_DIR):
    """{series_uid: [CandidateInfoTuple, ...]}: the candidates of each scan."""
    by_series = defaultdict(list)
    for info in get_candidate_info_list(require_on_disk, data_dir):
        by_series[info.series_uid].append(info)
    return dict(by_series)


if __name__ == "__main__":
    infos = get_candidate_info_list()
    nodules = [c for c in infos if c.is_nodule]
    print(f"{len(infos):,} candidates, {len(nodules):,} nodules, "
          f"{len(get_candidate_info_dict()):,} series")
    print(f"nodules without a matched diameter: {sum(c.diameter_mm == 0 for c in nodules)}")
    print(f"non-nodules inside an annotation:   {sum(c.diameter_mm > 0 for c in infos if not c.is_nodule)}")
    for c in infos[:3]:
        print(c)
    on_disk = get_candidate_info_list(require_on_disk=True)
    print(f"on disk: {len(on_disk):,} candidates in {len(get_series_on_disk())} scans")
    print("first scan:", *get_ct_paths(infos[0].series_uid), sep="\n  ")
