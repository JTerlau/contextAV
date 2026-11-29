#!/usr/bin/env python3
"""
parcel_profiles.py  --  electrode x parcel connectivity matrices from
the seed maps stored by the pipeline (output_seed_maps / output_seed_maps_struc).

Rows = the electrodes of a group CSV, columns = the parcels (or grouped regions)
of an atlas. One CSV per metric.

FUNCTIONAL  (--modality func, maps: *AvgRFz*.nii in output_seed_maps)
  <name>_func_mean_fz.csv      mean Fisher-z of the electrode's map in the parcel
  <name>_func_fc_fraction.csv  fraction of the electrode's top-(100-p)% positive
                               voxels (within the atlas) that lie in the parcel;
                               a row sums to 1 (compositional)
  <name>_func_enrichment.csv   fc_fraction / the parcel's share of the atlas
                               volume (1 = what the parcel's size predicts)

STRUCTURAL  (--modality struc, maps: *_strucmap.nii in output_seed_maps_struc)
  A strucmap voxel = number of the seed's fibres passing through that voxel.
  <name>_struc_fiber_counts.csv       per parcel, the MAXIMUM strucmap value:
                                      fibres of the seed passing through the
                                      parcel's most-traversed voxel. A lower
                                      bound on the number of seed fibres that
                                      reach (or pass through) the parcel.
  <name>_struc_fiber_proportions.csv  fiber_counts / the seed's total fibres
                                      (the map's maximum, reached in the seed
                                      itself): the fraction of the seed's fibres
                                      that reach the parcel, 0-1. Rows do not sum
                                      to 1 (a fibre reaches several parcels).
  These are pass-through measures read off voxel maps. Fibre ENDPOINTS and exact
  counts cannot be recovered from a .nii; for those use
  4_parcel_connectivity/seed_parcel_connectivity.m (works on the fibres).
  An electrode without a strucmap had no fibres crossing its seed -> row of 0
  (--missing-struc nan to leave such rows empty instead).

Both modalities also write <name>_<modality>_electrodes.csv (one row per
electrode: map file, seed parcel, distance to the nearest parcel, total fibres
for struc) and <name>_<modality>_parcels.csv (one row per parcel: voxels,
volume share, member atlas labels).

The atlas parcel containing the electrode is left out by default (its values
are dominated by the seed itself): at --level parcel that column is NaN; at a
grouped level (network, bilateral, ...) only that parcel's voxels are dropped
and the rest of the region is kept. --keep-seed-parcel keeps everything.

Atlas: --atlas <nii[.gz]> with --labels <txt> ("<id> <name> ..." as in
Lead-DBS / Schaefer *_order.txt, or "<abbr> <name> <id>" as in AAL).
Grouping (--level): parcel (default) | bilateral (AAL-style _L/_R merged) |
network / network_hemi (Schaefer; --collapse-17-to-7) | custom (--mapping CSV
with columns label,region).

Examples
  python3 parcel_profiles.py --modality func --csv groupA.csv --name groupA \\
      --maps-root run1/output_seed_maps --outdir matrices \\
      --atlas Schaefer2018_400Parcels_7Networks_order_FSLMNI152_2mm.nii.gz \\
      --labels Schaefer2018_400Parcels_7Networks_order.txt

  python3 parcel_profiles.py --modality struc --csv groupA.csv --name groupA \\
      --maps-root run1/output_seed_maps_struc --outdir matrices \\
      --atlas AAL3.nii --labels AAL3.txt --level bilateral
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

YEO17_TO_7 = {
    "VisCent": "Vis", "VisPeri": "Vis", "SomMotA": "SomMot", "SomMotB": "SomMot",
    "DorsAttnA": "DorsAttn", "DorsAttnB": "DorsAttn",
    "SalVentAttnA": "SalVentAttn", "SalVentAttnB": "SalVentAttn",
    "LimbicA": "Limbic", "LimbicB": "Limbic",
    "ContA": "Cont", "ContB": "Cont", "ContC": "Cont",
    "DefaultA": "Default", "DefaultB": "Default", "DefaultC": "Default",
    "TempPar": "Default",
}


# ---------------------------------------------------------------------------
# electrodes -> map files
# ---------------------------------------------------------------------------
def sanitize(s):
    s = re.sub(r'[^\w\-]', '_', str(s).strip())
    return re.sub(r'_+', '_', s)


def fmt_id(v):
    """1 -> '1', not '1.0' (matches how the seed files were named)."""
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    try:
        f = float(v)
        if f.is_integer():
            return str(int(f))
    except (TypeError, ValueError):
        pass
    return str(v).strip()


def read_electrodes(csv_path):
    """DataFrame with subj, elec, key, X, Y, Z (columns read directly, so
    integer ids are not upcast to floats)."""
    df = pd.read_csv(csv_path)
    subj_col = 'subj' if 'subj' in df.columns else 'subject'
    for c in (subj_col, 'elec', 'X', 'Y', 'Z'):
        if c not in df.columns:
            sys.exit(f"ERROR: {csv_path} needs columns subj (or subject), elec, X, Y, Z "
                     f"(missing '{c}')")
    out = pd.DataFrame({
        'subj': [fmt_id(v) for v in df[subj_col]],
        'elec': [fmt_id(v) for v in df['elec']],
        'X': df['X'].astype(float), 'Y': df['Y'].astype(float), 'Z': df['Z'].astype(float),
    })
    out['key'] = [sanitize(f"{s}_{e}") for s, e in zip(out['subj'], out['elec'])]
    if out['key'].duplicated().any():
        sys.exit(f"ERROR: duplicate subj/elec rows: {out.loc[out.key.duplicated(), 'key'].tolist()}")
    return out


def index_maps(root, pattern):
    """{electrode key: map file}. Files are '<key>_roi<anything><pattern>...nii'."""
    found = {}
    for f in sorted(Path(root).rglob(f"*_roi*{pattern}*.nii*"), key=lambda p: len(p.name)):
        key = f.name.split('_roi', 1)[0]
        found.setdefault(key, f)          # shortest name wins if several match
    return found


# ---------------------------------------------------------------------------
# atlas
# ---------------------------------------------------------------------------
def _is_int(t):
    return t.lstrip('-').isdigit()


def read_label_file(path):
    """{id: name} from '<id> <name> [...]' or '<abbr> <name> <id>' lines."""
    names = {}
    for line in Path(path).read_text().splitlines():
        tok = [t for t in re.split(r'[\t, ]+', line.strip()) if t]
        if len(tok) < 2 or tok[0].startswith('#'):
            continue
        if _is_int(tok[0]) and not _is_int(tok[1]):
            names[int(tok[0])] = tok[1]
        else:
            ints = [t for t in tok if _is_int(t)]
            words = [t for t in tok if not _is_int(t)]
            if ints and words:
                names[int(ints[-1])] = words[-1]
    return names


def schaefer_parts(name):
    """('LH', 'VisCent') from '17Networks_LH_VisCent_ExStr_1', else None."""
    parts = str(name).split('_')
    for i, p in enumerate(parts):
        if re.fullmatch(r'x?\d+Networks', p) and i + 2 < len(parts):
            return parts[i + 1], parts[i + 2]
    return None


def region_of(name, args, mapping):
    if args.level == 'parcel':
        return name
    if args.level == 'bilateral':
        if schaefer_parts(name):
            sys.exit("ERROR: --level bilateral needs mirror-image parcels (AAL-style _L/_R). "
                     "Schaefer LH/RH parcels are not homologous; use --level network.")
        m = re.match(r'^(.*?)[_-](L|R)$', name, flags=re.I)
        return m.group(1) if m else name
    if args.level in ('network', 'network_hemi'):
        sp = schaefer_parts(name)
        if sp is None:
            sys.exit(f"ERROR: --level {args.level} needs Schaefer labels; got '{name}'")
        hemi, net = sp
        if args.collapse_17_to_7:
            net = YEO17_TO_7.get(net, net)
        return f"{hemi}_{net}" if args.level == 'network_hemi' else net
    return mapping.get(name)                       # custom


def build_regions(args, nib, image, ref):
    """Regions on the map grid.

    Returns ({region: bool mask}, {region: [atlas labels]}, plab, plabels):
    plab is the per-voxel index (1..Q) of the original atlas label (0 = none),
    plabels the label name of each index -- used to exclude only the atlas
    parcel an electrode sits in, whatever the grouping level.
    """
    img = nib.load(args.atlas)
    if img.shape[:3] != ref.shape[:3] or not np.allclose(img.affine, ref.affine):
        img = image.resample_to_img(img, ref, interpolation='nearest',
                                    force_resample=True, copy_header=True)
    A = np.round(np.asarray(img.dataobj)).astype(int)
    if A.ndim > 3:
        A = A[..., 0]
    names = read_label_file(args.labels) if args.labels else {}
    if args.labels and not names:
        sys.exit(f"ERROR: no labels could be read from {args.labels}")

    mapping = {}
    if args.level == 'custom':
        m = pd.read_csv(args.mapping)
        mapping = dict(zip(m['label'].astype(str), m['region'].astype(str)))

    regions, members, missing_lab = {}, {}, []
    plab = np.zeros(A.shape, np.int32)
    plabels = []
    for v in (int(x) for x in np.unique(A) if x != 0):
        lab = names.get(v)
        if lab is None:
            if names:
                missing_lab.append(v)
            lab = f"parcel_{v}"
        if args.exclude and re.search(args.exclude, lab, re.I):
            continue
        r = region_of(lab, args, mapping)
        if r is None:
            continue
        m = A == v
        regions[r] = regions[r] | m if r in regions else m
        members.setdefault(r, []).append(lab)
        plabels.append(lab)
        plab[m] = len(plabels)
    if missing_lab:
        print(f"  WARNING: {len(missing_lab)} atlas values have no label (e.g. {missing_lab[:5]})")
    if not regions:
        sys.exit("ERROR: no regions (check --atlas, --labels, --level, --exclude)")
    return regions, members, plab, plabels


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--modality', choices=['func', 'struc'], required=True)
    ap.add_argument('--csv', required=True, help="electrodes: subj/subject, elec, X, Y, Z")
    ap.add_argument('--name', default='', help="output prefix (default: CSV file name)")
    ap.add_argument('--maps-root', required=True,
                    help="output_seed_maps (func) or output_seed_maps_struc (struc)")
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--map-pattern', default='',
                    help="default: AvgRFz (func) / strucmap (struc)")
    ap.add_argument('--atlas', required=True, help="integer label image (.nii/.nii.gz)")
    ap.add_argument('--labels', help="label text file for the atlas")
    ap.add_argument('--level', default='parcel',
                    choices=['parcel', 'bilateral', 'network', 'network_hemi', 'custom'])
    ap.add_argument('--collapse-17-to-7', action='store_true')
    ap.add_argument('--mapping', help="--level custom: CSV with columns label,region")
    ap.add_argument('--exclude', default='', help="regex of atlas labels to drop")
    ap.add_argument('--percentile', type=float, default=80,
                    help="func fc_fraction: voxels above this percentile of the "
                         "electrode's positive values (default 80 = top 20%%)")
    ap.add_argument('--keep-seed-parcel', action='store_true',
                    help="keep the parcel containing the electrode (default: NaN)")
    ap.add_argument('--seed-parcel-radius', type=float, default=3,
                    help="an electrode outside every parcel is assigned the nearest "
                         "parcel within this distance (mm) for the exclusion (default 3)")
    ap.add_argument('--missing-struc', choices=['zero', 'nan'], default='zero',
                    help="struc: row for an electrode without a strucmap (default zero)")
    args = ap.parse_args()
    if args.level == 'custom' and not args.mapping:
        sys.exit("ERROR: --level custom needs --mapping")

    import nibabel as nib
    from nilearn import image
    from scipy import ndimage

    func = args.modality == 'func'
    pattern = args.map_pattern or ('AvgRFz' if func else 'strucmap')
    name = sanitize(args.name or Path(args.csv).stem)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    # ---- electrodes and their maps ------------------------------------------
    el = read_electrodes(args.csv)
    maps = index_maps(args.maps_root, pattern)
    el['map_file'] = [str(maps.get(k, '')) for k in el['key']]
    el['map_found'] = el['map_file'] != ''
    print(f"{name}: {int(el.map_found.sum())}/{len(el)} '{pattern}' maps found under {args.maps_root}")
    if not el.map_found.any():
        sys.exit("ERROR: no maps found. Check --maps-root, --modality, --map-pattern.")
    ref = nib.load(el.loc[el.map_found, 'map_file'].iloc[0])

    # ---- atlas regions on the map grid -----------------------------------------
    regions, members, plab, plabels = build_regions(args, nib, image, ref)
    order = list(regions)                     # atlas label order (Schaefer: network order)
    masks = [regions[r] for r in order]
    P = len(order)
    brain = np.zeros(ref.shape[:3], bool)
    for m in masks:
        brain |= m
    n_brain = int(brain.sum())
    share = np.array([m.sum() / n_brain for m in masks])
    print(f"Atlas: {P} regions at level '{args.level}', {n_brain} voxels on the map grid")

    # region index per voxel (for fast per-region stats)
    lab = np.zeros(ref.shape[:3], np.int32)
    for j, m in enumerate(masks, 1):
        lab[m & (lab == 0)] = j
    # nearest ATLAS parcel of every voxel (for the seed-parcel exclusion)
    dist, (ii, jj, kk) = ndimage.distance_transform_edt(plab == 0, return_indices=True)
    vsz = float(np.mean(np.sqrt((ref.affine[:3, :3] ** 2).sum(0))))
    near = plab[ii, jj, kk]
    inv = np.linalg.inv(ref.affine)

    def seed_parcel(xyz):
        v = np.round(inv @ np.r_[xyz, 1])[:3].astype(int)
        if np.any(v < 0) or np.any(v >= np.array(ref.shape[:3])):
            return 0, np.nan
        d = dist[tuple(v)] * vsz
        return (int(near[tuple(v)]) if d <= args.seed_parcel_radius else 0), d

    sp = [seed_parcel(r[['X', 'Y', 'Z']].to_numpy(float)) for _, r in el.iterrows()]
    el['seed_parcel_idx'] = [j for j, _ in sp]
    el['seed_parcel'] = [plabels[j - 1] if j else '' for j, _ in sp]
    el['seed_region'] = [order[lab[plab == j].max() - 1] if j else '' for j, _ in sp]
    el['dist_to_parcel_mm'] = [d for _, d in sp]

    # ---- per-electrode metrics ------------------------------------------------------
    N = len(el)
    if func:
        M = {k: np.full((N, P), np.nan) for k in ('mean_fz', 'fc_fraction', 'enrichment')}
    else:
        M = {k: np.full((N, P), np.nan) for k in ('fiber_counts', 'fiber_proportions')}
        el['total_fibres'] = np.nan
    idx_all = lab[brain] - 1                               # region index of each atlas voxel
    plab_b = plab[brain]

    for i, row in el.iterrows():
        if not row.map_found:
            if not func and args.missing_struc == 'zero':
                M['fiber_counts'][i] = 0
                M['fiber_proportions'][i] = 0
                el.loc[i, 'total_fibres'] = 0
            continue
        img = nib.load(row.map_file)
        if img.shape[:3] != ref.shape[:3] or not np.allclose(img.affine, ref.affine):
            img = image.resample_to_img(img, ref, interpolation='continuous',
                                        force_resample=True, copy_header=True)
        d = np.asarray(img.dataobj, dtype=np.float64)
        if d.ndim > 3:
            d = d[..., 0]
        d[~np.isfinite(d)] = np.nan
        v = d[brain]
        idx = idx_all
        if not args.keep_seed_parcel and row.seed_parcel_idx:
            keep_vox = plab_b != row.seed_parcel_idx       # drop the seed's atlas parcel
            v, idx = v[keep_vox], idx_all[keep_vox]

        if func:
            ok = np.isfinite(v)
            s = np.bincount(idx[ok], weights=v[ok], minlength=P)
            n = np.bincount(idx[ok], minlength=P)
            M['mean_fz'][i] = np.where(n > 0, s / np.maximum(n, 1), np.nan)
            pos = v[ok & (v > 0)]
            if pos.size:
                top = ok & (v > np.percentile(pos, args.percentile))
                frac = np.bincount(idx[top], minlength=P) / max(top.sum(), 1)
                gone = np.bincount(idx, minlength=P) == 0       # region fully excluded
                frac[gone] = np.nan
                M['fc_fraction'][i] = frac
                M['enrichment'][i] = frac / share
        else:
            v = np.nan_to_num(v)
            mx = np.full(P, 0.0)
            np.maximum.at(mx, idx, v)                        # per-region maximum
            mx[np.bincount(idx, minlength=P) == 0] = np.nan  # region fully excluded
            total = float(np.nanmax(d))                      # fibres through the seed
            M['fiber_counts'][i] = mx
            M['fiber_proportions'][i] = mx / total if total > 0 else 0
            el.loc[i, 'total_fibres'] = total

        if (i + 1) % 100 == 0:
            print(f"  {i + 1}/{N}")

    # ---- write ---------------------------------------------------------------------
    idx_cols = pd.MultiIndex.from_frame(el[['subj', 'elec']])
    for k, mat in M.items():
        f = out / f"{name}_{args.modality}_{k}.csv"
        pd.DataFrame(mat, index=idx_cols, columns=order).to_csv(f)
        print(f"Wrote {f.name}  ({N} electrodes x {P} regions)")

    keep = ['subj', 'elec', 'key', 'X', 'Y', 'Z', 'map_found', 'map_file',
            'seed_parcel', 'seed_region', 'dist_to_parcel_mm'] + ([] if func else ['total_fibres'])
    el[keep].to_csv(out / f"{name}_{args.modality}_electrodes.csv", index=False)
    pd.DataFrame({'region': order, 'n_voxels': [int(m.sum()) for m in masks],
                  'volume_share': share,
                  'members': [';'.join(members[r]) for r in order]}
                 ).to_csv(out / f"{name}_{args.modality}_parcels.csv", index=False)
    if not func:
        nomap = int((~el.map_found).sum())
        if nomap:
            print(f"{nomap} electrodes have no strucmap -> "
                  f"{'rows of 0' if args.missing_struc == 'zero' else 'rows of NaN'} "
                  "(check the Stage 3 logs: 'no fibres' = real zero, 'NOT COMPUTED' = rerun)")
    print(f"Done. Results in {out}")


if __name__ == '__main__':
    main()