# Melanin- and linewidth-corrected pulse-ox on the Open Oximetry dataset

This folder holds four MATLAB scripts that analyze the OpenOximetry Repository.
Together they take the raw blood-gas, photoplethysmography (PPG) and
skin-reflectance records to three calibrations of arterial oxygen saturation
(SaO2). The goal is to compare how skin melanin affects each calibration.

The scripts run in order, A to D. Each script saves a `.mat` file that the later
scripts read.

## How to cite

If you use this code, please cite the following work. The manuscript is in
preparation, and this section will give the full reference when it is published.

- Blaney, G., Frias, J., Durbha, R., Fantini, S., & Koomson, V. Melanin- and
  linewidth-corrected pulse-oximetry. Manuscript in preparation (2026).

## What you need

- **MATLAB** with these toolboxes:

  - Signal Processing Toolbox (script B)
  - Statistics and Machine Learning Toolbox (scripts B, C and D)
  - Optimization Toolbox (scripts C and D)

  We tested the scripts with MATLAB R2025b.

- **The OpenOximetry Repository, version 1.1.1**, from PhysioNet:
  <https://physionet.org/content/openox-repo/1.1.1/>.
  This is a restricted-access dataset. You need a PhysioNet account, and you
  must sign the PhysioNet Restricted Health Data Use Agreement on the project
  page before you can download the files.

- **The WFDB Toolbox for MATLAB, version 0.10.0**:
  <https://physionet.org/content/wfdb-matlab/0.10.0/>.
  Only script B uses it, to read the raw PPG with `rdsamp`. The toolbox needs
  the Java Virtual Machine that comes with MATLAB, so do not start MATLAB with
  `-nojvm`.

All other code and data ship in `deps/`.

## Setup

### 1. Download the dataset

Sign in to PhysioNet, sign the data use agreement, then use the ZIP link on the
project page or run this command in a terminal:

```bash
wget -r -N -c -np --user YOUR_PHYSIONET_USERNAME --ask-password https://physionet.org/files/openox-repo/1.1.1/
```

The download is about 5.6 GB. The `wget` command puts the files in
`physionet.org/files/openox-repo/1.1.1/` below the folder where you ran it.
Find the folder that holds `bloodgas.csv`, `encounter.csv`, `patient.csv`,
`spectrophotometer.csv` and the `waveforms/` folder. This is your **data
folder**.

### 2. Install the WFDB Toolbox

Download and unzip the toolbox as the WFDB project page tells you. The unzipped
toolbox has a folder named `mcode` that holds `rdsamp.m`. This is your **WFDB
folder**. You do not need to add it to your MATLAB path yourself, because
script B does that.

### 3. Put your paths into the scripts

Open each script and replace the empty string with your path. Use the full
path to the folder, not to a file.

| Script                  | Line | Set it to                          |
| ----------------------- | ---- | ---------------------------------- |
| `A_loadSaO2_openox.m`   | 6    | `dataRoot = "<your data folder>";` |
| `B_extractRoR_openox.m` | 6    | `dataRoot = "<your data folder>";` |
| `B_extractRoR_openox.m` | 11   | `wfdbPath = "<your WFDB folder>";` |
| `C_extractM_openox.m`   | 6    | `dataRoot = "<your data folder>";` |
| `D_calibrate_openox.m`  | 11   | `dataRoot = "<your data folder>";` |

For example:

```matlab
dataRoot = "/home/you/physionet.org/files/openox-repo/1.1.1";
wfdbPath = "/home/you/wfdb-app-toolbox/mcode";
```

On Windows, a path such as `"C:\data\physionet.org\files\openox-repo\1.1.1"`
also works.

### 4. Set the MATLAB Current Folder

In MATLAB, make this folder (the one that holds this README) the Current Folder.
This is necessary for three reasons:

- Scripts C and D find `deps/` with a relative path.
- Every script saves its `.mat` file in the Current Folder.
- Script D reads the `.mat` files of A, B and C from the Current Folder.

## Run the scripts

Run the four scripts in order. Type these names in the Command Window, or open
each file and click **Run**:

```matlab
A_loadSaO2_openox
B_extractRoR_openox
C_extractM_openox
D_calibrate_openox
```

Some important points:

- **Each script starts with `clear`,** which deletes all variables in your
  workspace. Save your work first.
- **A new run overwrites the `.mat` files of an earlier run** in this folder.
- **Run time:** on our 32-thread Linux workstation, the four scripts took about
  2.5 minutes in total. Most of that time was script B; each of the others took
  about 10 seconds or less.
- **Normal messages:**
  - Each script prints a `Saved ... .mat` line when it finishes.
  - Script C also prints one `Fit N: ... spectra past R^2 threshold` line per
    fit, and an `lsqnonlin` message ("Local minimum possible.") after each fit.
    These messages are normal.
- **The MATLAB path:**
  - Script B adds the WFDB folder to the MATLAB path, and it stays there for
    the rest of your MATLAB session.
  - Scripts C and D add `deps/` and remove it again at the end.

## What each script does

| Script                  | Reads                                             | Writes                         |
| ----------------------- | ------------------------------------------------- | ------------------------------ |
| `A_loadSaO2_openox.m`   | `bloodgas.csv`, `encounter.csv`                   | `SaO2.mat`                     |
| `B_extractRoR_openox.m` | `waveforms/*/*_ppg.hea`, `*_ppg.dat`, `*_2hz.csv` | `RoR.mat`                      |
| `C_extractM_openox.m`   | `spectrophotometer.csv`, `encounter.csv`          | `dermisProps.mat`, `Mfrac.mat` |
| `D_calibrate_openox.m`  | `patient.csv`, `SaO2.mat`, `RoR.mat`, `Mfrac.mat` | `calib.mat`                    |

### A: Load the arterial saturation

1. Reads the blood-gas table.
2. Removes rows that:

   - have no saturation or sample number;

   - have no encounter;

   - have a saturation above 100 %;

   - have a patient and encounter pair that is not in `encounter.csv`.
3. Takes the median saturation of each blood draw.

**Output.** `SaO2.mat` holds the table `SaO2`, with one row per draw and the
variables `encounter_id`, `patient_id`, `draw_sample` and `SaO2` (percent).

### B: Measure the ratio-of-ratios

For each PPG record, script B:

1. **Reads the record.** It reads the red and infrared (IR) PPG with `rdsamp`,
   and reads the reference SpO2 trace and the blood-draw markers from the 2 Hz
   file.
2. **Flags artifacts.** It flags spikes and baseline steps in the PPG.
3. **Aligns the clocks.** The PPG clock is not synchronized with the monitor
   clock, so B builds a slow ratio-of-ratios trace. It then cross-correlates that trace
   with the reference SpO2 trace to find the clock offset.
4. **Measures each draw.**

   - B takes a window at the aligned time of each blood draw.

   - It finds the heart rate from the IR spectrum and splits the signal into
     beats.

   - It computes one ratio-of-ratios per beat, as (peak-to-peak / mean) for red
     divided by the same for IR.

   - It rejects outlier or poor quality beats.

**Output.** `RoR.mat` holds the table `Pts`, with one row per accepted draw and
these variables:

| Variable                      | Contents                                |
| ----------------------------- | --------------------------------------- |
| `encounter_id`, `draw_sample` | Identify the blood draw                 |
| `RoR_pp`                      | Median ratio-of-ratios of the draw      |
| `nBeats_pp`                   | Beats kept                              |
| `scatter_pp`                  | Relative scatter of the beats           |
| `sync_dt`                     | Clock correction, in seconds            |
| `sync_r`                      | Peak correlation of the clock alignment |

You can change the thresholds in the `params` block at the top of the script.

### C: Measure skin melanin from reflectance spectra

1. **Loads the spectra.** Script C reads the reflectance spectra.

2. **Removes bad spectra.** It removes spectra that are incomplete, saturated
   or too dark.

3. **Averages the replicates.** For each patient and measurement site, it
   removes outlier replicates and averages the remaining ones into one
   spectrum.

4. **Computes ITA.** It computes the CIE L\*a\*b\* color and the individual
   typology angle (ITA) of each spectrum.

5. **Fits a skin model to all spectra together.** The model has three parts:

   - a specular surface term;

   - a melanin epidermis with a path of twice the thickness;

   - a diffusion-theory dermis, integrated over the illumination and
     measurement apertures of the Konica Minolta CM-700d.

   As shipped, the melanin volume fraction is fit per spectrum. Total
   hemoglobin, tissue saturation, the Rayleigh fraction and the specular
   factor are fit as one value for all spectra.

6. **Repeats the fit.** It removes each spectrum whose own R² is below a
   threshold, then fits again, until all remaining spectra pass.

7. **Reduces to encounters.** For each encounter, it averages the finger sites
   (dorsal and palmar) of the patient who owns the encounter in
   `encounter.csv`.

**Outputs.**

- `Mfrac.mat` holds the table `Mfrac`, with one row per encounter and these
  variables:

  | Variable       | Contents                                            |
  | -------------- | --------------------------------------------------- |
  | `encounter_id` | Identifies the encounter                            |
  | `Mfrac`        | Mean melanin volume fraction of the finger sites    |
  | `Mfrac_max`    | Largest melanin volume fraction of the finger sites |
  | `ITA`          | Individual typology angle, in degrees               |
  | `n_sites`      | Number of finger sites used                         |

- `dermisProps.mat` holds:

  - `props`, the values fit for all spectra together;
  - `info`, the settings and the gate counts;
  - `fitOut`, the full fit result.

  No later script reads `dermisProps.mat`. It is a record of the fit.

You can change these settings at the top of the script:

- **Parameters to fit:** `fitFor`, `sampDep` and `bnds`.
- **Quality thresholds:** `qc...`.
- **Sites:** `fitSites` (sites that enter the fit) and `fingerSites` (sites
  averaged per encounter).

Fitting total hemoglobin, tissue saturation or a scattering parameter per
spectrum is very slow.

### D: Calibrate and cross-validate

Script D joins `RoR.mat`, `SaO2.mat` and `Mfrac.mat` into one calibration set,
and fits three calibrations:

| Case | Model                                                                                                                                                                                              |
| ---- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1    | Straight line of SaO2 against the ratio-of-ratios                                                                                                                                                  |
| 2    | Modified Beer-Lambert law with the hemoglobin extinction at 660 and 910 nm; fits a pathlength ratio and an offset                                                                                  |
| 3    | The same as Case 2, but with extinction and pathlength weighted by the source spectrum (IR full width at half maximum of 50 nm, red half of that) and by the melanin transmission of the epidermis |

1. **Builds the forward model.** For Cases 2 and 3, script D models a 15 mm
   slab of bulk finger tissue. It computes the transmittance and the mean
   pathlength at each wavelength.
2. **Fits all data.** It fits each case to the full calibration set.
3. **Cross-validates.** It repeats these steps 200 times:

   - It draws a random training set of the smallest size that meets the
     training-set criteria of the FDA 2013 premarket guidance:
     - 10 subjects, of whom at least 2 are darkly pigmented;
     - both sexes;
     - at least 200 draws with SaO2 from 70 % to 100 %.

   - It fits each case on the training set and tests it on all other patients.

   - It records the RMS error of the training set and of the test set.

   - It records the slope of the mean test error of each patient against the
     melanin or ITA of that patient.

Dark pigmentation comes from the race categories listed in `fda.darkRace`.

**Output.** `calib.mat` holds the struct `calib`, with:

- the global fit of each case (`gSlope1`, `gOffset1`, `gLratio2`, `gOffset2`,
  `gLratio3`, `gOffset3`);
- the FDA settings (`fda`);
- the per-patient table (`patInfo`);
- the cross-validation results (`cv`): training and test RMS error, whether
  the training error meets the 3 % limit, the test slopes, and the fitted
  values of each repeat.

You can change the source wavelengths and widths (`lamRED`, `lamIR`, `fwhmIR`,
`fwhmRatio`), the FDA criteria (`fda`) and the number of repeats (`nCV`) at the
top of the script.

If a file named `bulkProps.mat` that holds a struct `props` is in this folder,
script D uses its `tHb`, `StO2`, `musp500` and `bScat` values in place of the
default bulk tissue values. Nothing in this folder writes that file.

## Files in `deps/`

| File                                                         | Purpose                                                                                        |
| ------------------------------------------------------------ | ---------------------------------------------------------------------------------------------- |
| `makeE.m`                                                    | Extinction spectra of tissue chromophores                                                      |
| `Bext.mat`, `Wext.mat`, `Lext.mat`, `Cext.mat`, `CCOext.mat` | Extinction data read by `makeE.m`: hemoglobin, water, lipid, collagen and cytochrome c oxidase |
| `skinPars.m`                                                 | Default optical properties of the dermis and epidermis                                         |
| `epiTransmittance.m`                                         | Melanin transmission of the epidermis                                                          |
| `n2A.m`                                                      | Refractive-index mismatch parameter for the diffusion boundary                                 |

A function used by more than one script is in `deps/`. A function used by only
one script is a local function at the bottom of that script. A function copied
from another repository says where it came from in its header.

## Troubleshooting

| Message                                                                                                        | Cause and fix                                                                                                                                                                                      |
| -------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Unable to find or open 'bloodgas.csv'` (or another `.csv`)                                                    | `dataRoot` is empty or wrong. Set it to the folder that holds the `.csv` files.                                                                                                                    |
| Script B prints `Warning: PPG read failed for <encounter>: Undefined function 'rdsamp' ...` for each encounter | `wfdbPath` is empty or wrong. Set it to the toolbox `mcode` folder, which holds `rdsamp.m`, and run B again. **B does not stop for this error:** it still saves `RoR.mat`, but the table is empty. |
| `skinPars` (or `makeE`) is not found in the current folder or on the MATLAB path                               | The Current Folder is not this folder.                                                                                                                                                             |
| `SaO2.mat` (or `RoR.mat`, `Mfrac.mat`) is not found in the current folder or on the MATLAB path, in script D   | Run scripts A, B and C first, from this folder, and keep this folder as the Current Folder.>                                                                                                       |

## License

The code in this repository is released under the GNU General Public License,
version 3 (GPL-3.0). See [`LICENSE`](LICENSE).

This repository does not include the OpenOximetry data or the WFDB Toolbox.
Get both from PhysioNet under their own terms. The data use the PhysioNet
Restricted Health Data License 1.5.0.

---

This readme and function headers were drafted by Claude Opus 5 and proofed by the human authors. The code including its algorithms and analysis are the responsibility of the human authors alone.

Giles Blaney, PhD and Jodee Frias
