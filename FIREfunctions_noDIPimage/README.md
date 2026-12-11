# FRC / FIRE resolution without DIPimage

The functions in `FIREfunctions` (Nieuwenhuizen et al., Nat Methods 2013) need the
DIPimage 2.x toolbox, which is no longer distributed for current MATLAB versions and is
awkward to install on clusters. This folder has plain-MATLAB versions of the functions used
to compute the FIRE resolution from localizations:

| function | what it does |
|---|---|
| `postoresolution.m` | FIRE resolution (and bounds, FRC curve, resolution vs time) from localizations |
| `postofrc.m` | FRC curve from localizations (random half-split of time blocks) |
| `binlocalizations.m` | bin localizations into an image (replaces the `cHistRecon` mex file) |
| `frc.m` | FRC curve of two images |
| `frctoresolution.m` | resolution and bounds from an FRC curve (1/7 threshold) |
| `fire_radialsum.m` | ring sums, as DIPimage `radialsum` |
| `isect.m` | crossings of two curves |

Same names and inputs as the originals, so existing scripts only need the other `addpath`.
**Do not put `FIREfunctions` and `FIREfunctions_noDIPimage` on the path together.**

Requirements: MATLAB only (tested with R2022a). No mex files and no compiling. The
Curve Fitting Toolbox is used for the loess smoothing of the FRC curve when it is
available, as in the original. Without it a fallback Gaussian smoothing is used, with a
warning, and the results will differ slightly.

## Check against the original

On the NPC example data (`example_FRC_noDIPimage.m`), the FIRE value, its bounds and the
FRC curve agree with `FIREfunctions` + DIPimage 2.5:
- 9 runs: 3 settings (x,y,t / x,y only / 3 repeats at zoom 10) × 3 random seeds;
- FIRE and bounds identical to 4 decimals;
- FRC curves differ by < 1e-7, the single precision of DIPimage;
- binned images identical.

This version is also about 3× faster.

With `rng(1)` the example gives FIRE 16.5043 px = 82.52 nm (bounds 80.02–85.15 nm). The
result depends on the random half-split: other seeds gave 13.8–16.5 px for these data, so
use `reps > 1` or several seeds for a final number.

Differences from the original, only in the resolution-vs-time output (5th output of
`postoresolution`):
- with time stamps, the fractions select by time stamp, as documented (the original
  always selected by input order);
- a plain loop replaces `matlabpool`, which was removed from MATLAB.

## Running on Great Lakes

```bash
# once: get the code (or copy the folder to your home / turbo space)
git clone https://github.com/VeatchLab/Mean-Shift-Drift-Correction.git
cd Mean-Shift-Drift-Correction

# interactive test on a login node (small jobs only) or in an interactive job
module load matlab            # 'module avail matlab' lists the versions
matlab -batch "example_FRC_noDIPimage"
# expected: FIRE 16.5043 px = 82.52 nm (bounds 80.02 - 85.15 nm)
```

For real data, submit a batch job. `run_frc_greatlakes.sbat` (in this folder) is a template;
edit the account, the MATLAB command and the paths, then `sbatch run_frc_greatlakes.sbat`.
Memory: a 4000 × 4000 image needs well under 2 GB; much larger images (e.g. 20000 px) need
several GB per image.

The drift correction itself (`compute_drift_2D/3D`) uses the `Fcrosspairs` mex files.
Linux builds (`Fcrosspairs.mexa64`, `Fcrosspairs_3D.mexa64`) are included. If MATLAB
reports that they cannot be loaded, rebuild them on Great Lakes from the repository folder:

```bash
module load matlab
matlab -batch "mex Fcrosspairs.c; mex Fcrosspairs_3D.c"
```
