# contextAV

Analysis code and source data for an intracranial EEG (iEEG) study of context-dependent
anticipation across a **visual** and an **auditory** version of the same task.

Across 19 patients the analyses relate three quantities to each other:

- **ΔRT** — the behavioural benefit of a predictive context (reaction-time difference
  between conditions), computed separately for the visual and the auditory task;
- **ΔHFA** — the anticipatory high-frequency-activity difference (70–150 Hz, −0.5 to 0 s
  before the target) per electrode, again per task;
- **network membership / connectivity** — where an electrode sits relative to canonical
  cortical networks, either by atlas overlap or by its normative resting-state
  functional connectivity profile.

The repository is organised by figure. Each folder contains the scripts that produce the
panels of that figure and the plotted values as source data.

```
contextAV/
├── fig1/   behaviour: ΔRT visual vs. ΔRT auditory
├── fig2/   ΔHFA vs. ΔRT, and ΔHFA visual vs. auditory
└── fig3/   cross-task decoding and network/connectivity analyses
    └── normative_connectome_approach/   seed-based connectome pipeline (own README)
```

---

## fig1 — Behaviour

| File | Purpose |
|---|---|
| `plot_RTdiff_scatter.m` | Spearman correlation between ΔRT in the visual and the auditory task, with bootstrap CIs (`bootci`, 1e5 resamples) and a 1e4-iteration permutation test; plots the spearman rho with CI bar and the subject scatter, saved as SVG |
| `RTdiff.xlsx` | Source data: one row per subject, columns `RTdiff_visual`, `RTdiff_auditory` |

## fig2 — Anticipatory HFA and behaviour

| File | Purpose |
|---|---|
| `corr_dHFA_dRT.m` | Correlates ΔRT with mean ΔHFA across electrodes, separately for modality-general (`gen`) and modality-selective (`sel`) channels; set `context` to `'contextV'` or `'contextA'` at the top. Subjects with fewer than 3 qualifying channels are set to NaN |
| `corr_hfaDiff_A_V.m` | Correlates ΔHFA in the visual with ΔHFA in the auditory task over modality-general channels |
| `corr_RTdiff_res.m` | Repeats the fig1 ΔRT correlation after regressing ΔHFA out of ΔRT in each task, and tests the change in spearman rho |
| `source data/data_vis.xlsx`, `source data/data_aud.xlsx` | One row per subject, columns `dRT`, `dHFA_gen`, `dHFA_sel` |

All three analyses use the same inference scheme as fig1: Spearman rho, bootstrap CIs, permutation p-values.

## fig3 — Cross-task decoding and networks

| File | Purpose |
|---|---|
| `cross_decoding.m` | Per subject: regularised LDA (`fitcdiscr`, γ = 0.5, uniform priors) on time-averaged HFA (−0.5 to 0 s) over modality-general channels. Within-task accuracy is leave-one-out cross-validated; cross-task accuracy trains on one modality and tests on the other (V→A and A→V). Saves `<subID>_cross_decoding.mat` |
| `plot_boxplot_crossdec.m` | Collects the four accuracies per subject, tests accuracies against chance (one-sided Wilcoxon signed-rank vs. 0.5), and draws the box plots |
| `electrodes_in_networks.m` | Assigns electrodes to network masks by nearest-voxel distance in MNI space: the Multiple-Demand mask, and Schaefer parcels selected by label (`SalVentAttn`, `Cont`, …). Returns per-network `inside` flags and distances |
| `test_networks.m` | Loads the atlases, calls `electrodes_in_networks` per subject, forms `minDiff = min(ΔHFA_visual, ΔHFA_auditory)` per electrode, fits `diffA ~ diffV + (1\|subject)` to relate ΔHFA across tasks, and fits `minDiff ~ network + (1\|subject)` with `fitlme` for each network (Bonferroni-corrected across networks); plots the ΔHFA scatter, the electrode render and the in/out violin plots |
| `plot_network_conn_scatter.m` | Same mixed model on the connectome-derived profiles (`Connectivity ~ minDiff + (1\|subject)`) for MD, SalVentAttn, SomMot and Default, with the scatter and fitted CI band |

### fig3 source data

| File | Contents |
|---|---|
| `accuracy.xlsx` | 19 × 4: `acc_withinA`, `acc_withinV`, `acc_crossAV`, `acc_crossVA` |
| `dHFA_perElectrode.xlsx` | 372 modality-general electrodes: `subID`, `dHFA_vis`, `dHFA_aud` |
| `binary_network_masks.csv` | Same 372 electrodes: `subID` plus in/out flags (0/1) for `MDN`, `SAN`, `SMN`, `DMN` |
| `<network>_7mmradius_network_profile.csv` | Per electrode: `minDiff` and normative `Connectivity` (Fisher z) to that network, at a 7 mm seed radius |

### normative_connectome_approach/

Seed-based pipeline that estimates each electrode's whole-brain functional connectivity
from the GSP 1000 normative connectome (via Lead-DBS) and summarizes it per Yeo network,
for seed radii of 5–10 mm. It has its own README with the step-by-step instructions, plus
`config.sh` (cluster paths) and `requirements.txt` (Python environment). The SLURM submit
scripts assume a cluster; its output tables under `dfs/network_profiles/` are committed,
so the statistics — fitted in `plot_network_conn_scatter.m` — can be reproduced without
rerunning the connectome step.

---

## Requirements

**MATLAB** (tested with R2023b) with the Statistics and Machine Learning Toolbox
(`fitlme`, `fitcdiscr`, `bootci`, `signrank`), plus:

- [FieldTrip](https://www.fieldtriptoolbox.org/download) (tested with `fieldtrip-20241025`) — `ft_read_mri`, `ft_read_atlas`
- [cbrewer2](https://www.mathworks.com/matlabcentral/fileexchange/58350) — colormaps in `test_networks.m`
- `violinPlot` (Distribution Plot toolbox) — violins in `test_networks.m`

**Python ≥ 3.11** for the connectome pipeline: `pip install -r fig3/normative_connectome_approach/requirements.txt`
(nibabel, nilearn, pandas, statsmodels, matplotlib).

### Project helper functions

The figure scripts call lab-internal helpers that live in the main analysis repository,
not here. They are needed only to rerun an analysis from the raw iEEG data — the plotting
and statistics can be reproduced from the source-data tables above.

| Helper | Role |
|---|---|
| `run_startup(profile)` | Returns `env` with `env.subjects` and the data paths (`env.path.data`, `env.path.main`); profiles used here are `'local'` and `'cluster_local'` |
| `iEEG_context_func_behavdata(subjects, flag)` | Returns `behavdata`, including `behavdata.RTdiff.visual` / `.auditory` |
| `get_chIdx(env, subID)` | Logical channel indices: `.gen` (context-general) and `.sel.(context)` (context-selective) |
| `jt_shuffle`, `sem`, `AVcolors`, `plot_elecs_dfbeta` | Permutation shuffling, standard error, the figure colour scheme, surface rendering of electrodes |

Expected per-subject data files under `env.path.data/<contextV|contextA>/<subID>/`:
`<subID>_hfa.mat`, `<subID>_hfa_diff.mat`, `<subID>_hfa_responses.mat`, `<subID>_reg.mat`
(electrode positions and anatomical labels), `<subID>_cross_decoding.mat`.

## Atlases

Not redistributed here — download and point the scripts at them.

| Atlas | Files | Source |
|---|---|---|
| Multiple-Demand (MD) | `allParcels-MD-HE197.nii` (whole MD) or `MDnetwork.nii` (core) | [Fedorenko Lab, MIT](https://www.evlab.mit.edu/resources-all/download-parcels) — fMRI in 197 participants, MNI152 2 mm |
| Schaefer 2018, 400 parcels | `Schaefer2018_400Parcels_17Networks_order_FSLMNI152_2mm.nii` + `..._order.txt` (fig3 MATLAB); `..._7Networks_..._2mm.nii.gz` + `.txt` (connectome pipeline) | [Yeo Lab / CBIG](https://github.com/ThomasYeoLab/CBIG/tree/master/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations) |

In `electrodes_in_networks.m` the CON mask is built from Schaefer parcels whose names
contain `SalVentAttn` and the FPCN mask from those containing `Cont`.

## Paths to set before running

The scripts contain hard-coded or placeholder paths that must be edited for your machine:

1. `fig3/test_networks.m` — `md_file` and `schaefer_file` (absolute paths to the 2 mm NIfTIs).
2. `fig3/electrodes_in_networks.m` — `schaefer_txt` (the Schaefer label `.txt`); it is a
   placeholder comment and MATLAB will not run the file until it is filled in.
3. `fig3/plot_network_conn_scatter.m` — the line assigning `T` must load the
   `<network>_7mmradius_network_profile.csv` files (e.g. with `readtable`); likewise a placeholder.
4. `fig3/normative_connectome_approach/config.sh` — `LEAD_DIR`, `SPM_DIR`, `MATLAB_MODULE`.

## Reproducing a figure from source data

Every panel's plotted values are in the `source data` folders (`fig1/RTdiff.xlsx` for
fig1). Load the table and skip the per-subject loop at the top of the corresponding
script; the statistics below it run unchanged, e.g.

```matlab
T = readtable('fig1/RTdiff.xlsx');
r  = corr(T.RTdiff_visual, T.RTdiff_auditory, 'type', 'spearman', 'rows', 'complete');
ci = bootci(100000, @(x,y) corr(x, y, 'type', 'spearman', 'rows', 'complete'), ...
            T.RTdiff_visual, T.RTdiff_auditory);
```
