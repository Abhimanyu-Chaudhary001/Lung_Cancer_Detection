# Lung Cancer Detection

Lung nodule detection on CT scans, using the [LUNA16](https://luna16.grand-challenge.org/) dataset.

The project is at an early stage. So far it has:

- **[`Code/candidate_info.py`](Code/candidate_info.py)**: loads the LUNA16 candidate list. It joins `candidates.csv` (every candidate location with its nodule label) with `annotations.csv` (radiologist-marked nodules with diameters). It also finds the `.mhd` / `.raw` CT files for each scan.
- **[`Code/explore.ipynb`](Code/explore.ipynb)**: exploratory data analysis of `annotations.csv` and `candidates.csv`: nodule sizes, class imbalance, where candidates sit in the lungs, and how well the candidates cover the annotated nodules.

## Dataset

The dataset (about 112 GB) is not in this repository. Download it from the [LUNA16 challenge site](https://luna16.grand-challenge.org/Download/) and extract it into a folder next to this repo's `Code/` folder:

```
Lung_Cancer_Detection/
├── Code/
└── LUNA Dataset/
    ├── annotations.csv
    ├── candidates.csv
    ├── subset0/ … subset9/      # *.mhd + *.raw CT scans
    └── …
```

You only need `annotations.csv` and `candidates.csv` to build the candidate list. The `subset*` folders hold the CT scans themselves, and you can extract as many of them as you have room for.

If the data is somewhere else, set the `LUNA_DATA_DIR` environment variable to that folder:

```bash
export LUNA_DATA_DIR="/path/to/LUNA Dataset"
```

## Setup

- `candidate_info.py` uses only the standard library and runs on Python 3.8 or newer.
- The notebook needs Python 3.11 or newer and the packages in [`requirements.txt`](requirements.txt):

  ```bash
  pip install -r requirements.txt
  ```

## Usage

Run the loader on its own to check that the data is found and read correctly:

```bash
python Code/candidate_info.py
```

This prints how many candidates, nodules and scans there are, and how many scans are on disk.

To use it from your own code:

```python
from candidate_info import get_candidate_info_list, get_candidate_info_dict, get_ct_paths

infos = get_candidate_info_list()                      # all candidates, nodules first, largest first
infos = get_candidate_info_list(require_on_disk=True)  # only scans you have downloaded

c = infos[0]
c.is_nodule, c.diameter_mm, c.series_uid, c.center_xyz  # centre is (x, y, z) in mm

by_scan = get_candidate_info_dict()                    # {series_uid: [candidates]}
mhd_path, raw_path = get_ct_paths(c.series_uid)
```

The notebook finds the data the same way as `candidate_info.py` (including `LUNA_DATA_DIR`). You can start Jupyter from `Code/` or from the project root. Its last section draws CT slices from the extracted `subset0/` folder.
