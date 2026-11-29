# Normative functional connectivity of iEEG electrodes

For each electrode we estimate its whole-brain functional connectivity (FC)
from a normative resting-state connectome (GSP 1000, via Lead-DBS) and summarise
that FC per Yeo network (Schaefer 400 / 7-network atlas).

The statistics — testing whether connectivity to each network depends on the
electrode's `minDiff` — are not part of this pipeline. They are run in
`../plot_network_conn_scatter.m`, which fits `Connectivity ~ minDiff + (1|subject)`
per network and draws the scatter plots.

## Pipeline at a glance

| Step | What it does | Run with | Output |
|---|---|---|---|
| 0 | Electrode table: one row per electrode with MNI coordinates and `minDiff` | already provided | `dfs/mod_gen_df.csv` |
| 1 | Draw a sphere around each electrode and compute its whole-brain FC map | `generate_seed_maps/submit_seed_maps.sh` (SLURM) | `runs/<r>mm/output_seed_maps/**/*AvgRFz*.nii` |
| 2 | Average each FC map within each of the 7 Yeo networks (wide table: one row per electrode) | `generate_parcel_connectivity/parcel_profiles.py` | `dfs/network_profiles/<r>mm/mod_gen_elecs_func_mean_fz.csv` |

`<r>` is the seed radius in mm. The analysis was run for r = 5, 6, 7, 8, 9 and 10.

## Folder layout

```
normative_connectome_approach/
├── config.sh                      paths to Lead-DBS, SPM, MATLAB (edit once)
├── requirements.txt               Python packages
├── dfs/
│   ├── mod_gen_df.csv             Step 0: electrode table (pipeline input)
│   └── network_profiles/<r>mm/    Step 2 output, one folder per radius
├── generate_seed_maps/            Step 1
│   ├── submit_seed_maps.sh        ← the only script you run
│   └── stage1_make_rois.sh, make_seed_rois.m, stage2_prepare_batches.sh,
│       prepare_batches.py, lead_mapper_template.json, stage3_run_maps.sh
└── generate_parcel_connectivity/  Step 2
    └── parcel_profiles.py
```

Run every command below from the `normative_connectome_approach/` folder.

---

## Setup (once)

1. Install MATLAB (tested with R2023b), SPM12 and [Lead-DBS](https://www.lead-dbs.org),
   with the GSP 1000 connectome under `<lead_dbs>/connectomes/fMRI/`.
2. Set `LEAD_DIR`, `SPM_DIR` and `MATLAB_MODULE` in `config.sh`.
3. Install the Python packages: `pip install -r requirements.txt`
4. Download the Schaefer 2018 atlas, 400 parcels / 7 networks, in 2 mm resolution:
   `Schaefer2018_400Parcels_7Networks_order_FSLMNI152_2mm.nii.gz` and
   `Schaefer2018_400Parcels_7Networks_order.txt`. The commands below assume
   they are in `atlas/`.

---

## Step 0: Electrode table

`dfs/mod_gen_df.csv` has one row per electrode. The pipeline uses these columns:

| column | meaning |
|---|---|
| `subject` | subject ID |
| `elec` | electrode number within the subject |
| `X`, `Y`, `Z` | MNI coordinates (mm) |
| `minDiff` | the electrode's value used as the predictor in the statistics |

An electrode's ID throughout the pipeline is `<subject>_<elec>`, e.g. `1_9`.

## Step 1: FC map per electrode

This step submits three chained SLURM jobs:

1. make a sphere of radius `r` around each electrode,
2. split the electrodes into batches,
3. run Lead-DBS on each batch to get a whole-brain Fisher-z FC map per electrode.

```bash
for r in 5 6 7 8 9 10; do
  bash generate_seed_maps/submit_seed_maps.sh --csv dfs/mod_gen_df.csv --run runs/${r}mm --radius $r
done
```

Check progress with `squeue -u $USER`. When the jobs finish, each electrode has
an FC map in `runs/<r>mm/output_seed_maps/maps_NNN/<subject>_<elec>_roi..._AvgRFz.nii`.
If a batch fails, rerun only that batch:
`bash generate_seed_maps/submit_seed_maps.sh --csv dfs/mod_gen_df.csv --run runs/7mm --radius 7 --skip-roi --array-range <N>`.

## Step 2: Average FC per network (wide table)

For every electrode, this averages its FC map over the voxels of each of the 7
Yeo networks. The Schaefer parcel that contains the electrode is left out, so
the seed doesn't inflate its own network.

```bash
for r in 5 6 7 8 9 10; do
  python3 generate_parcel_connectivity/parcel_profiles.py --modality func \
      --csv dfs/mod_gen_df.csv --name mod_gen_elecs \
      --maps-root runs/${r}mm/output_seed_maps \
      --atlas atlas/Schaefer2018_400Parcels_7Networks_order_FSLMNI152_2mm.nii.gz \
      --labels atlas/Schaefer2018_400Parcels_7Networks_order.txt \
      --level network \
      --outdir dfs/network_profiles/${r}mm
done
```

The main output is `dfs/network_profiles/<r>mm/mod_gen_elecs_func_mean_fz.csv`,
with one row per electrode and one column per network:

| subj | elec | Vis | SomMot | DorsAttn | SalVentAttn | Limbic | Cont | Default |
|---|---|---|---|---|---|---|---|---|
| 1 | 9 | -0.016 | 0.250 | -0.001 | 0.144 | -0.026 | -0.054 | -0.020 |


## Statistics

The statistics and the figures are produced in MATLAB, in
`../plot_network_conn_scatter.m`. For each network it fits
`Connectivity ~ minDiff + (1|subject)` with `fitlme`, Bonferroni-corrects across
the networks tested, and plots connectivity against `minDiff` with the fitted
confidence band.

The long-format tables it reads — one row per electrode × network, with `minDiff`
merged in from `dfs/mod_gen_df.csv` — are committed under
`dfs/network_profiles/<r>mm/noseedmask_electrode_network_profiles.csv`, so the
models can be refitted without rerunning Steps 1–2. The per-network tables for the
7 mm radius used in the figure are in `../source data/`.
