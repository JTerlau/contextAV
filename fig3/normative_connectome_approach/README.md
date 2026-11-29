# Normative functional connectivity of iEEG electrodes

For each electrode we estimate its whole-brain functional connectivity (FC)
from a normative resting-state connectome (GSP 1000, via Lead-DBS), summarise
that FC per Yeo network (Schaefer 400 / 7-network atlas), and test whether
connectivity to each network depends on the electrode's `minDiff` with linear
mixed models.

## Pipeline at a glance

| Step | What it does | Run with | Output |
|---|---|---|---|
| 0 | Electrode table: one row per electrode with MNI coordinates and `minDiff` | already provided | `dfs/mod_gen_df.csv` |
| 1 | Draw a sphere around each electrode and compute its whole-brain FC map | `generate_seed_maps/submit_seed_maps.sh` (SLURM) | `runs/<r>mm/output_seed_maps/**/*AvgRFz*.nii` |
| 2 | Average each FC map within each of the 7 Yeo networks (wide table: one row per electrode) | `generate_parcel_connectivity/parcel_profiles.py` | `dfs/network_profiles/<r>mm/mod_gen_elecs_func_mean_fz.csv` |
| 3 | Reshape to long format (one row per electrode × network) and add `minDiff` | `results.ipynb`, cell *CREATE LONG FORMAT DF* | `dfs/network_profiles/<r>mm/noseedmask_electrode_network_profiles2.csv` |
| 4 | Fit the LMMs, correct for multiple comparisons, plot across radii | `results.ipynb`, *Network Analysis* | figures + `dfs/network_profiles/seeded_network_betas_qvals_across_radius.csv` |

`<r>` is the seed radius in mm. The analysis was run for r = 5, 6, 7, 8, 9 and 10.

## Folder layout

```
normative_connectome_approach/
├── config.sh                      paths to Lead-DBS, SPM, MATLAB (edit once)
├── requirements.txt               Python packages
├── results.ipynb                  Steps 3–4
├── dfs/
│   ├── mod_gen_df.csv             Step 0: electrode table (pipeline input)
│   └── network_profiles/<r>mm/    Steps 2–3 outputs, one folder per radius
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
| `minDiff` | the electrode's value used as the predictor in Step 4 |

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


## Step 3: Long format + `minDiff`

The LMMs need one row per electrode × network. In `results.ipynb`, run the
first three cells: imports, loading `mod_gen_df`, and **CREATE LONG FORMAT DF**.
That cell does the following:

```python
func_mean_fz_df = pd.read_csv(PROFILES_DIR / '7mm/mod_gen_elecs_func_mean_fz.csv')

networks = ['Vis', 'SomMot', 'DorsAttn', 'SalVentAttn', 'Limbic', 'Cont', 'Default']
long_df = func_mean_fz_df.melt(id_vars=['subj', 'elec'], value_vars=networks,
                               var_name='Network', value_name='Connectivity')

# electrode ID, used to add minDiff from the electrode table
long_df['key']    = long_df['subj'].astype(str) + '_' + long_df['elec'].astype(str)
mod_gen_df['key'] = mod_gen_df['subject'].astype(str) + '_' + mod_gen_df['elec'].astype(str)
long_df = long_df.merge(mod_gen_df[['key', 'minDiff']], on='key', how='left', validate='many_to_one')

long_df['group'] = 'mod_gen_elecs'
long_df = long_df.rename(columns={'subj': 'Subject', 'elec': 'Electrode'})
long_df = long_df[['group', 'Subject', 'Electrode', 'key', 'minDiff', 'Network', 'Connectivity']]
long_df.to_csv(PROFILES_DIR / '7mm/noseedmask_electrode_network_profiles2.csv', index=False)
```

For other radii, change `7mm` in both paths. The result looks like this:

| group | Subject | Electrode | key | minDiff | Network | Connectivity |
|---|---|---|---|---|---|---|
| mod_gen_elecs | 1 | 9 | 1_9 | -0.261 | Vis | -0.016 |
| mod_gen_elecs | 1 | 9 | 1_9 | -0.261 | SomMot | 0.250 |

## Step 4: Statistics

The rest of `results.ipynb` does this for each network:

- fits `Connectivity ~ minDiff` with a random intercept per subject,
- corrects the p-values across the networks tested (FWER/Bonferroni or FDR),
- plots the fit,
- repeats this for every radius and plots the slope (β) against radius.

The per-radius results are saved to
`dfs/network_profiles/seeded_network_betas_qvals_across_radius.csv`.

---


