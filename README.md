# Ultra-low-field MRI for personalized DLPFC rTMS targeting

Analysis code for the manuscript *Ultra-low-field MRI for personalized DLPFC rTMS targeting* (Valter, Khadka, Bikson, Datta).

The study asks whether a portable 64 mT MRI scan, enhanced with SynthSR, can replace a 3T scan for two forms of personalized left-DLPFC targeting:

- **T1–T15:** 15 published MNI coordinates, mapped into each participant with SynthMorph.
- **T16:** a parcel-guided target, the junction of HCP-MMP1.0 areas 46, 9-46d and a9-46v, located on FreeSurfer surfaces registered to the atlas with MSMSulc.

Each target is located once from the 3T scan and once from the low-field scan. The low-field target is moved into 3T space with a rigid transform (`mri_robust_register`, initialized with a SynthMorph rigid estimate). The two are then compared by distance and by the electric field each coil placement produces at the 3T target (SimNIBS, MagStim D70 coil).

## Data

OpenNeuro [ds006557](https://openneuro.org/datasets/ds006557) version 1.0.2: 23 healthy adults, 3T (GE SIGNA Premier, session `GE`) and 64 mT (Hyperfine Swoop, session `HFC`). The download steps are part of `run_ds006557_charm.ps1` and `synthsr/run_synthsr.ps1`.

## Software

| Software | Version | Used for |
|---|---|---|
| SimNIBS | 4.5 | `charm` head models, coil placement, OnlineFEM E-field simulations |
| FreeSurfer (Docker image `freesurfer/freesurfer:7.4.1`) | 7.4.1 | SynthSR, SynthStrip, SynthMorph, `mri_robust_register`, `recon-all` |
| HCPpipelines | commit `ec7295569797d08deae36df1821bb07e40c65cea` | fs_LR templates and the MSMSulc configuration |
| MSM | v3.0 (official binary) | MSMSulc surface registration |
| Connectome Workbench | 1.3.2 | surface operations |
| Python 3 | numpy, scipy, pandas, nibabel | target mapping, statistics |
| hcp_utils | 0.1.0 | HCP-MMP1.0 data files used to build the atlas label file |

FreeSurfer tools need a FreeSurfer license (free from the FreeSurfer website). It is not included here; put your own copy at `targeting/license.txt`.

## Folder layout

All scripts work on one study folder (`DS006557_ROOT`, by default `~/data/ds006557_3T`), mounted as `/data` inside the FreeSurfer container:

```
run_ds006557_charm.ps1, charm_lowmem.ini, manifest.csv   (3T download + charm; writes nifti/ and charm/)
synthsr/    run_synthsr.ps1, manifest_lowfield.csv
targeting/  dlpfc_coords_mni.txt (Table 1), scripts/  (MNI-coordinate targets, E-field)
parcel/     scripts/ (recon-all, E-field for T16), scripts/surface/ (MSMSulc and junction)
```

## Pipeline

1. **3T head models** (Windows PowerShell): `run_ds006557_charm.ps1` (run from the study folder) downloads the 3T T1w and T2w scans and runs SimNIBS `charm`. `charm_lowmem.ini` was used to re-run the surface step one hemisphere at a time in four participants that ran out of memory.
2. **SynthSR** (Windows PowerShell + Docker): `synthsr/run_synthsr.ps1` downloads the 64 mT isotropic scans and runs `mri_synthsr --lowfield`. Only the T1w output is used.
3. **Brain extraction and registrations** (FreeSurfer container): `targeting/scripts/run_fs_all.sh` runs SynthStrip, the SynthMorph rigid SynthSR→3T estimate, and SynthMorph MNI→subject registration (affine, then deformable).
4. **Rigid alignment of low-field to 3T** (FreeSurfer container): `targeting/scripts/run_robust.sh` runs `mri_robust_register`, initialized with the SynthMorph rigid estimate. Its output, `ss2t1_robustinit_ras.lta`, moves every low-field target (T1–T16) into 3T space.
5. **MNI-coordinate targets T1–T15:** `python3 targeting/scripts/map_targets.py targeting` writes `targeting/results/targets_and_errors_rigid-robust.csv`. `qc_registration.py targeting` prints the brain-mask Dice checks.
6. **Cortical surfaces** (FreeSurfer container): `parcel/scripts/run_recon.sh` runs `recon-all` on the 3T T1w and the SynthSR image of each participant (46 reconstructions).
7. **Parcel-guided target T16** (Linux, with `HCPPIPEDIR`, `wb_command` and `msm` available):
   ```bash
   python3 parcel/scripts/surface/make_atlas.py <hcp_utils>/data parcel/atlas
   for d in parcel/fs/sub-HYPE*_3T parcel/fs/sub-HYPE*_SS; do
     s=$(basename $d)
     bash parcel/scripts/surface/surf_reg.sh $d parcel/surf/$s
     python3 parcel/scripts/surface/junction.py parcel/surf/$s MSMSulc
   done
   python3 parcel/scripts/surface/combine.py parcel/surf targeting MSMSulc parcel/results/junction_targets_MSMSulc.csv
   python3 parcel/scripts/surface/parcel_overlap.py parcel/surf targeting parcel/results/parcel_overlap_MSMSulc.csv
   ```
   `qc_plot.py` draws the parcels and junctions on the midthickness surface for visual checks.
8. **E-field simulations** (SimNIBS): `simnibs_python targeting/scripts/run_efield.py` (T1–T15) and `simnibs_python parcel/scripts/run_efield_parcel.py` (T16). `validate_efield.py` compares OnlineFEM with a standard SimNIBS simulation for one coil position.
9. **Statistics:** `python3 targeting/scripts/analyze_results.py targeting/results/` (T1–T15) and `python3 parcel/scripts/surface/analyze_parcel.py parcel/results targeting/results` (T16).

## Corrections

- 2026-12-22: In SimNIBS the coil's y-axis points away from the coil handle. Earlier versions of `run_efield.py`, `run_efield_parcel.py` and `validate_efield.py` passed the handle reference point directly as the coil's y-direction, so the simulated handle pointed 45° anterior-medial instead of posterior-lateral. The scripts now set the coil's y-axis explicitly to the reverse of the target-to-reference direction, projected onto the scalp tangent plane (`coil_mat` in the two simulation scripts), so the handle points along the projected target-to-reference direction as described in the Methods. All simulations were rerun.

## License

Free to use, modify and share for noncommercial purposes (research, teaching, personal use) under the [PolyForm Noncommercial License 1.0.0](LICENSE.md). Commercial use requires permission from the authors.

## Citation

If you use this code, please cite the manuscript (reference to be added on publication).
