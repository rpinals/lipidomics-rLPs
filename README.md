# lipidomics-rLPs

Code to build the lipidomics figures from the raw data: Figures 1 and 2 and Extended Data
Figures Human 1-3 and Mouse.

## Setup

Python 3.12 and a LaTeX installation (some text is rendered with `usetex`). Python package dependencies are listed in `requirements.txt`. No specialized hardware is required. Tested operating system: Windows 11.

```
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt      # .venv/bin/pip on macOS/Linux
```

Typical installation time on a standard desktop: 5 min, assuming Python and LaTeX are already installed.

## Data

`data/raw/mouse/` contains the mouse lipidomics workbooks.

Human data generated in this study using ROSMAP samples contain potentially re-identifiable information and are not included in this repository. These data will be made available upon publication through the AD Knowledge Portal under controlled access. Researchers may request access by submitting a Data Use Certificate. Once obtained, place the human data in the following directory:

```
data/raw/human/Cohort1/  brain_lipidomics.xlsx  csf_lipidomics.xlsx  plasma_lipidomics.xlsx
                         sample_volume.xlsx  projid_key.csv  distribution_spreadsheet.xlsx
data/raw/human/Cohort2/  brain_lipidomics.xlsx  csf_lipidomics.xlsx
                         sample_volume.xlsx  projid_key.csv  distribution_spreadsheet.xlsx
```

## Run

From the repository root:

```
python analysis/human/preprocess.py
python analysis/mouse/preprocess.py
python assemble_fig1.py
python assemble_fig2.py
python assemble_extdatafig_human_1.py
python assemble_extdatafig_human_2.py
python assemble_extdatafig_human_3.py
python assemble_extdatafig_mouse.py
```

Pre-processing writes `data/processed/`; figures are written to `figures/`.

Demo using the included mouse data: run `python analysis/mouse/preprocess.py` followed by `python assemble_extdatafig_mouse.py`. Expected outputs are processed mouse data in `data/processed/` and the mouse Extended Data figure in `figures/`. Typical demo runtime on a standard desktop: 5 min.

Each human donor is assigned a `donor_id` (`hs_1` ... `hs_68`) in place of the ROSMAP `projid`, which is
used only inside pre-processing and is not written to `data/processed/`.

## Layout

- `analysis/human/preprocess.py`, `analysis/mouse/preprocess.py`: raw data to processed tables.
- `analysis/`, `analysis/human/`, `analysis/mouse/`: one function per figure panel, named for what
  it shows, plus shared statistics (`utils.py`), styling (`style.py`) and layout helpers
  (`layout.py`).
- `assemble_*.py`: lay out each figure and call the panel functions.
