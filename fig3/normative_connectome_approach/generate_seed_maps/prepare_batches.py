#!/usr/bin/env python3
"""
prepare_batches.py  --  Stage 2 of the seed-map pipeline.

Given the folder of seed ROIs written by Stage 1 (<id>_roi.nii), this:

  1. writes a master list of every seed                 -> <run>/all_seeds.txt
  2. splits it into batches of --batch-size             -> <run>/batch_seeds/seeds_NNN.txt
  3. writes one Lead-DBS job JSON per batch and modality, from the template:
       func  -> <jobs-dir>/run_func_seed_lead_job_NNN.json
                (lcm.func.do=1, lcm.struc.do=0, odir=<maps-dir>/maps_NNN/)
       struc -> <struc-jobs-dir>/run_struc_seed_lead_job_NNN.json
                (lcm.func.do=0, lcm.struc.do=1, odir=<struc-maps-dir>/maps_NNN/)

Both modalities share the same seed lists, so batch NNN contains the same seeds
for functional and structural maps.

Install-specific paths in the template (Lead-DBS root, connectome folder,
genetics folder) are filled in from --lead-dir, so the template itself holds no
user paths.

Structural note: Lead-DBS (cs_dmri_conseed_map.m) ignores lcm.odir for
seed-based structural maps and writes <seed>_conn-<tag>_strucmap.nii next to
each seed; stage3_run_maps.sh moves them into maps_NNN/. Seeds are globbed as
*_roi.nii so such a file is never mistaken for a seed.

Batch numbers are zero-padded to 3 digits to match the SLURM array task id.
"""

import argparse
import json
import math
import os
from copy import deepcopy
from pathlib import Path


# Friendly names -> the exact strings Lead-DBS expects in lcm.func.connectome
# ("<connectome name>><subset name>", matched verbatim against the installed
# connectome's definition -- check the subset names of your install).
FUNC_CONNECTOME_ALIASES = {
    "gsp":            "GSP 1000 v2 (Cohen 2023)>Full Set",
    "gsp-100":        "GSP 1000 v2 (Cohen 2023)>First 100 Subjects",
    "gsp-5":          "GSP 1000 v2 (Cohen 2023)>First 5 Subjects",
    "gsp-1":          "GSP 1000 v2 (Cohen 2023)>First Subject",
    "ppmi":           "PPMI 74 Patients 15 Controls (Horn 2017)>Full Set",
    "ppmi-patients":  "PPMI 74 Patients 15 Controls (Horn 2017)>Patients",
    "ppmi-controls":  "PPMI 74 Patients 15 Controls (Horn 2017)>Controls",
    "ppmi-patients1": "PPMI 74 Patients 15 Controls (Horn 2017)>Patients, 1st Half",
    "ppmi-patients2": "PPMI 74 Patients 15 Controls (Horn 2017)>Patients, 2nd Half",
}

# Structural connectomes: the folder name under <lead_dir>/connectomes/dMRI/
STRUC_CONNECTOME_ALIASES = {
    "hcp32": "MGH-USC HCP 32 (Horn 2017)",
    "hcp":   "MGH-USC HCP 32 (Horn 2017)",
}

# lcm.struc.espace -> output grid (cs_dmri_conseed.m): 1=2mm, 2=1mm, 3=5mm
ESPACE_CHOICES = {1: "2 mm (222.nii)", 2: "1 mm (111.nii)", 3: "5 mm (555.nii)"}


def resolve(name, aliases):
    """Accept a friendly alias or an exact Lead-DBS string."""
    if name is None or str(name).strip() == "":
        return None
    return aliases.get(name.strip().lower(), name)


def fill_install_paths(job, lead_dir):
    """Point the template's install-specific fields at this Lead-DBS install."""
    root = str(Path(lead_dir).resolve()) + "/"
    job["earoot"] = root
    prefs = job.setdefault("prefs", {})
    prefs.setdefault("lc", {})["datadir"] = root + "connectomes/"
    prefs.setdefault("genetics", {})["dbdir"] = (
        root + "templates/space/MNI152NLin2009bAsym/genetics/")
    prefs.setdefault("conda", {})["install_path"] = os.path.expanduser("~/.leaddbs/miniforge")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed-dir", required=True, help="folder with *_roi.nii seeds")
    ap.add_argument("--batch-dir", required=True, help="output folder for seeds_NNN.txt")
    ap.add_argument("--all-seeds", required=True, help="path of the master seed list")
    ap.add_argument("--template", required=True, help="Lead-DBS template job JSON")
    ap.add_argument("--lead-dir", required=True, help="Lead-DBS install (fills template paths)")
    ap.add_argument("--batch-size", type=int, default=50)
    ap.add_argument("--chunk", type=int, default=10, help="prefs.lcm.chunk value")
    ap.add_argument("--modality", choices=["func", "struc", "both"], default="func")

    ap.add_argument("--jobs-dir", help="output folder for functional job JSONs")
    ap.add_argument("--maps-dir", help="root of the functional maps_NNN folders")
    ap.add_argument("--connectome", default=None,
                    help=("functional connectome alias or verbatim Lead-DBS string; "
                          "omitted = keep template value. Aliases: "
                          + "; ".join(f"{k} -> {v}" for k, v in FUNC_CONNECTOME_ALIASES.items())))
    ap.add_argument("--struc-jobs-dir", help="output folder for structural job JSONs")
    ap.add_argument("--struc-maps-dir", help="root of the structural maps_NNN folders")
    ap.add_argument("--struc-connectome", default="hcp32",
                    help="structural connectome alias (hcp32) or dMRI folder name")
    ap.add_argument("--struc-espace", type=int, default=1, choices=sorted(ESPACE_CHOICES),
                    help="structural output grid: 1=2mm (default), 2=1mm, 3=5mm")
    args = ap.parse_args()

    do_func = args.modality in ("func", "both")
    do_struc = args.modality in ("struc", "both")
    if do_func and not (args.jobs_dir and args.maps_dir):
        raise SystemExit("ERROR: --jobs-dir and --maps-dir are required for func")
    if do_struc and not (args.struc_jobs_dir and args.struc_maps_dir):
        raise SystemExit("ERROR: --struc-jobs-dir and --struc-maps-dir are required for struc")

    seed_dir = Path(args.seed_dir)
    batch_dir = Path(args.batch_dir)
    batch_dir.mkdir(parents=True, exist_ok=True)

    # 1. every seed ROI, sorted for reproducibility (only *_roi.nii)
    seeds = sorted(str(p.resolve()) for p in seed_dir.glob("*_roi.nii"))
    if not seeds:
        raise SystemExit(f"ERROR: no *_roi.nii seeds found in {seed_dir}")
    Path(args.all_seeds).write_text("\n".join(seeds) + "\n")
    print(f"Wrote master list: {args.all_seeds}  ({len(seeds)} seeds)")

    with open(args.template) as f:
        template = json.load(f)
    try:
        template_func = template["lcm"]["func"]["connectome"]
        template_struc = template["lcm"]["struc"]["connectome"]
    except (KeyError, TypeError):
        raise SystemExit("ERROR: template lacks lcm.func.connectome / lcm.struc.connectome. "
                         "Is this a Lead-DBS lead-mapper job?")
    fill_install_paths(template, args.lead_dir)

    func_conn = resolve(args.connectome, FUNC_CONNECTOME_ALIASES) or template_func
    struc_conn = resolve(args.struc_connectome, STRUC_CONNECTOME_ALIASES) or template_struc
    if do_func:
        print(f"Functional connectome: '{func_conn}'")
    if do_struc:
        print(f"Structural connectome: '{struc_conn}'  (grid {ESPACE_CHOICES[args.struc_espace]})")

    targets = []
    if do_func:
        targets.append(("func", Path(args.jobs_dir), Path(args.maps_dir)))
    if do_struc:
        targets.append(("struc", Path(args.struc_jobs_dir), Path(args.struc_maps_dir)))
    for _, jd, md in targets:
        jd.mkdir(parents=True, exist_ok=True)
        md.mkdir(parents=True, exist_ok=True)

    n_batches = math.ceil(len(seeds) / args.batch_size)
    for i in range(n_batches):
        sid = f"{i + 1:03d}"
        batch_file = batch_dir / f"seeds_{sid}.txt"
        batch_file.write_text("\n".join(seeds[i * args.batch_size:(i + 1) * args.batch_size]) + "\n")

        for modality, jobs_dir, maps_dir in targets:
            job = deepcopy(template)
            lcm = job.setdefault("lcm", {})
            lcm["seeds"] = [str(batch_file)]
            lcm["odir"] = str(maps_dir / f"maps_{sid}") + "/"
            lcm["cmd"] = 1                      # seed-to-voxel maps
            func = lcm.setdefault("func", {})
            struc = lcm.setdefault("struc", {})
            if modality == "func":
                func["do"], struc["do"] = 1, 0
                func["connectome"] = func_conn
            else:
                func["do"], struc["do"] = 0, 1
                struc["connectome"] = struc_conn
                struc["espace"] = args.struc_espace
            job.setdefault("prefs", {}).setdefault("lcm", {})["chunk"] = args.chunk
            (jobs_dir / f"run_{modality}_seed_lead_job_{sid}.json").write_text(
                json.dumps(job, indent=2))

    for modality, jobs_dir, _ in targets:
        print(f"[{modality}] {n_batches} job JSONs (<= {args.batch_size} seeds each) in {jobs_dir}")


if __name__ == "__main__":
    main()
