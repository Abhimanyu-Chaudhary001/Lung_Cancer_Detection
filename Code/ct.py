"""Load a LUNA16 CT scan (.mhd header + .raw voxels) as a numpy array.

    from ct import Ct

    ct = Ct(series_uid)
    ct.hu_a              # float32 array, shape (slices, rows, cols) = (index, row, col)
    ct.origin_xyz        # world position of voxel (0, 0, 0), mm
    ct.spacing_xyz       # voxel size, mm
    irc = ct.xyz_to_irc(candidate.center_xyz)   # candidate centre -> array index
    ct.hu_a[irc]         # its voxel value

    ct_chunk, center_irc = ct.get_raw_candidate(candidate.center_xyz, width_irc=(32, 48, 48))
    ct_chunk.shape       # (32, 48, 48), candidate at ct_chunk[16, 24, 24]

The .mhd file is a small text header (size, spacing, origin, orientation);
SimpleITK reads it and loads the matching .raw file of int16 Hounsfield units.
"""

import functools

import numpy as np
import SimpleITK as sitk

from candidate_info import get_ct_paths

# Hounsfield units: air is -1000, water 0, bone up to ~1000+. Values outside this range
# (e.g. -3024 outside the scanner's field of view, metal implants) are clipped by default.
HU_RANGE = (-1000.0, 1000.0)

# Default chunk size (index, row, col): 32 slices x 48 x 48 voxels, about 40-80 mm x 34 mm x 34 mm
# at typical spacing, enough to hold the largest (~32 mm) LUNA16 nodules.
WIDTH_IRC = (32, 48, 48)

# Fill value for parts of a chunk that fall outside the scan: air.
PAD_HU = -1000.0


def load_mhd(mhd_path, hu_range=HU_RANGE):
    """Read a .mhd/.raw pair.

    Returns (hu_a, origin_xyz, spacing_xyz, direction):
      hu_a        -- float32 array (index, row, col), i.e. (z, y, x); clipped to hu_range unless None
      origin_xyz  -- np.array (x, y, z), mm
      spacing_xyz -- np.array (x, y, z), mm per voxel
      direction   -- 3x3 np.array, orientation of the voxel axes in world space
    """
    image = sitk.ReadImage(str(mhd_path))            # also reads the .raw named in the header
    hu_a = sitk.GetArrayFromImage(image).astype(np.float32)   # SimpleITK returns (z, y, x)
    if hu_range is not None:
        hu_a.clip(*hu_range, out=hu_a)
    origin_xyz = np.array(image.GetOrigin())
    spacing_xyz = np.array(image.GetSpacing())
    direction = np.array(image.GetDirection()).reshape(3, 3)
    return hu_a, origin_xyz, spacing_xyz, direction


def xyz_to_irc(center_xyz, origin_xyz, spacing_xyz, direction):
    """World (x, y, z) in mm -> nearest array index (index, row, col)."""
    cri = np.linalg.inv(direction) @ (np.asarray(center_xyz) - origin_xyz) / spacing_xyz
    return tuple(int(v) for v in np.rint(cri)[::-1])


def irc_to_xyz(center_irc, origin_xyz, spacing_xyz, direction):
    """Array index (index, row, col) -> world (x, y, z) in mm."""
    cri = np.asarray(center_irc, dtype=float)[::-1]
    return tuple(float(v) for v in direction @ (cri * spacing_xyz) + origin_xyz)


class Ct:
    """One CT scan, found by series UID in the subset*/ folders."""

    def __init__(self, series_uid, hu_range=HU_RANGE):
        self.series_uid = series_uid
        self.mhd_path, self.raw_path = get_ct_paths(series_uid)
        self.hu_a, self.origin_xyz, self.spacing_xyz, self.direction = load_mhd(self.mhd_path, hu_range)

    def xyz_to_irc(self, center_xyz):
        return xyz_to_irc(center_xyz, self.origin_xyz, self.spacing_xyz, self.direction)

    def irc_to_xyz(self, center_irc):
        return irc_to_xyz(center_irc, self.origin_xyz, self.spacing_xyz, self.direction)

    def get_raw_candidate(self, center_xyz, width_irc=WIDTH_IRC):
        """Crop a block of the scan centred on a candidate.

        center_xyz -- candidate centre in world mm, e.g. CandidateInfoTuple.center_xyz
        width_irc  -- chunk size in voxels (index, row, col)

        Returns (ct_chunk, center_irc):
          ct_chunk   -- float32 array of shape width_irc; the candidate sits at
                        ct_chunk[w_i // 2, w_r // 2, w_c // 2]. Any part outside the
                        scan is filled with air (PAD_HU) so the candidate stays centred.
          center_irc -- the candidate's (index, row, col) in the full scan array
        """
        center_irc = self.xyz_to_irc(center_xyz)
        width = np.asarray(width_irc, dtype=int)
        start = np.asarray(center_irc) - width // 2          # chunk corner in scan coordinates
        end = start + width

        lo = np.maximum(start, 0)                            # part that lies inside the scan
        hi = np.minimum(end, self.hu_a.shape)
        ct_chunk = np.full(width, PAD_HU, dtype=np.float32)
        if np.all(hi > lo):
            src = tuple(slice(a, b) for a, b in zip(lo, hi))
            dst = tuple(slice(a, b) for a, b in zip(lo - start, hi - start))
            ct_chunk[dst] = self.hu_a[src]
        return ct_chunk, center_irc

    def __repr__(self):
        return f"Ct({self.series_uid!r}, shape={self.hu_a.shape}, spacing_xyz={tuple(round(float(v), 3) for v in self.spacing_xyz)})"


@functools.lru_cache(1)
def get_ct(series_uid):
    """Cached Ct: a scan is ~100-300 MB as float32, so keep only the last one."""
    return Ct(series_uid)


def get_ct_raw_candidate(series_uid, center_xyz, width_irc=WIDTH_IRC):
    """(ct_chunk, center_irc) for one candidate, reusing the cached scan."""
    return get_ct(series_uid).get_raw_candidate(center_xyz, width_irc)


if __name__ == "__main__":
    from candidate_info import get_candidate_info_list

    nodule = next(c for c in get_candidate_info_list(require_on_disk=True) if c.is_nodule)
    ct = get_ct(nodule.series_uid)
    print(ct)
    print(f"HU range: {ct.hu_a.min():.0f} to {ct.hu_a.max():.0f}")
    irc = ct.xyz_to_irc(nodule.center_xyz)
    print(f"nodule {nodule.diameter_mm:.1f} mm at xyz {tuple(round(v, 1) for v in nodule.center_xyz)} -> irc {irc}")
    print(f"back to xyz: {tuple(round(v, 1) for v in ct.irc_to_xyz(irc))}  (within one voxel)")
    print(f"HU at nodule centre: {ct.hu_a[irc]:.0f}")
    ct_chunk, center_irc = ct.get_raw_candidate(nodule.center_xyz)
    print(f"ct_chunk {ct_chunk.shape} around center_irc {center_irc}, "
          f"HU {ct_chunk.min():.0f} to {ct_chunk.max():.0f}")
