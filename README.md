# LiLF
Library for Low Frequencies

LiLF is a set of functions linked together in pipelines for the reduction of low-frequency interferometric data in radio astronomy. It is built upon LOFAR software. LiLF can be used on both LOFAR and uGMRT data.

- LOFAR: <https://www.astron.nl/telescopes/lofar/>
- uGMRT: <http://www.ncra.tifr.res.in/ncra/gmrt>

### Files:
- ~/.stagingrc >> with the login and pass for LTA archive, for example:
```
user = <username>
password = <password>
```
- ~/.surveys >> with the pass for the surveydb

- ~/.awe/Environment.cfg >> if you want to use the LiLF/scripts/LOFAR_stager.py to stage and download, your LTA credentials should be also in this file, for example:
```
[global]
database_user : <your username>
database_password : <your password>
```

### Container:
Check here if you want a container that can run the pipeline:
LiLF/container/docker_build.sh

# LBA data reduction

LOFAR LBA data are calibrated with `PiLL.py`, which runs the pipeline steps listed in a configuration file. You can run the full chain in one go, or run one step at a time to inspect the intermediate products before continuing.

## Citation

If you use LiLF in your work, please cite:

- [de Gasperin et al. 2019](https://ui.adsabs.harvard.edu/abs/2019A%26A...622A...5D/abstract): direction-independent calibration
- [de Gasperin et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..85D/abstract): direction-dependent calibration

Further references:

- [de Gasperin et al. 2018](https://ui.adsabs.harvard.edu/abs/2018A%26A...615A.179D/abstract): ionospheric systematic effects
- [de Gasperin et al. 2020b](https://ui.adsabs.harvard.edu/abs/2020A%26A...635A.150D/abstract): A-team source models (if A-team sources were demixed)

## Environment

We recommend running the pipeline inside the environment described above. Start the container, move to your working directory, and set the following variables. The example assumes LiLF is installed in `/opt/LiLF/`; replace this with your own path.

```bash
export PYTHONPATH=/opt/LiLF:$PYTHONPATH
export PATH=/opt/LiLF/scripts:$PATH
ulimit -n 8192
```

- `PYTHONPATH` lets the pipeline, its helper scripts and the DP3 Python steps import the `LiLF` modules.
- `PATH` makes the helper scripts in `scripts/` (e.g. `reweight.py`) callable by name.
- `ulimit -n 8192` raises the limit on open files, because the pipeline opens many files at the same time.

To avoid repeating these settings, add them to your `~/.bashrc`, or to a small script you `source` each time you enter the container.

# Overview

The whole pipeline is started with one command, `PiLL.py`, and one config file. The config file lists the **steps** to run. Each step is one of these pipelines:

| Step type | What it does |
|---|---|
| `download` | Downloads MSs from the LTA with a macaroon token |
| `setup` | Pre-processing: rescales flux, optional demixing, averages, renames, optionally tars |
| `calibrator` | Direction-independent calibration on the calibrator (PA, FR, ionosphere, bandpass) |
| `timesplit` | Applies the calibrator solutions to the target, flags, joins subbands, splits into 1 h chunks |
| `ddparallel` | Direction-dependent self-calibration in a few facets (DD phases, FR, subfield, amp-di) |
| `ddserial` | Direction-dependent calibration one calibrator at a time, then the final wide-field images |

## 1. The config file

### 1.1 Structure
```ini
# 1) global parameters (before the first [section])
working_dir = /local/work/<user>/dir
max_workers = 1

# 2) which sections to run, and in which order
steps = setup_tgt, timesplit, ...

# 3) one [section] per step
[setup_tgt]
type   = setup
input  = /local/work/<user>/ELAISN1/L2067612/uv
output = /local/work/<user>/ELAISN1/L2067612_preprocessed

[timesplit]
input_mss = ...

...
```

### 1.2 The `steps` line
- Commas separate steps that run **one after the other**.
- **Square brackets make a parallel group**: all steps in the brackets are started together, with up to `max_workers` at the same time, and the next step waits for all of them.

| `steps = …` | What runs |
|---|---|
| `setup` | `setup` |
| `setup_cal, setup_tgt, calibrator` | the three, one after the other |
| `[setup_cal, setup_tgt], calibrator, timesplit` | both setups together, then `calibrator`, then `timesplit` |
| `[ddparallel]` | a parallel group with one step: same as `ddparallel` |

Each step uses all CPU cores of the node. Running two steps in parallel (`max_workers` > 1) therefore splits the node between them. Usually `max_workers = 1` is the safer choice.

Rules for section names:
- Use only letters, digits and `_`, and start with a letter. Names like `setup-cal` cannot be parsed.
- Every name in `steps` must have a `[section]` with exactly that name, otherwise PiLL stops at start-up: `Step(s) [...] listed in 'steps' have no matching [section]`.
- A section that is not listed in `steps` is ignored. This is useful to keep a step's settings in the file without running it.

### 1.3 Section name and `type`
- **`type = <pipeline>`** chooses which pipeline a section runs (`setup`, `calibrator`, `timesplit`, `ddparallel`, `ddserial`, …).
- **Without `type`, the section name is used as the pipeline name.** `[setup]` runs `setup`.
- Use `type` when you need two sections of the same pipeline (`[setup_cal]` and `[setup_tgt]`), or when re-running a step under a new name (`[ddparallel_v2]`, see §6).
- **A misspelled key gives no error.** It is kept as an unused `[local]` parameter, and the real key keeps its default. Check parameter list in §2.

### 1.4 Where a parameter's value comes from
For every key, a step uses the **first** of these that is set:
1. the step's own `[section]`;
2. the **default for that step type** (tables in §2);
3. the global section at the top of the file (or the global default).

So a value in the global section only reaches a step if that step type has **no default** for that key. In practice the global section is used for: `working_dir`, `max_workers`, `dry_run`, `flag_ants`, `fill_missing_edges`, `userReg`. To change anything else, put it in the step's section.

## 2. Global parameters

| Key | Default | Meaning |
|---|---|---|
| `working_dir` | folder where PiLL is started | PiLL switches here before running. Logs, walkers and some temporary products go here |
| `max_workers` | `1` | how many steps of a parallel group (`[...]`) run at the same time |
| `dry_run` | `False` | print the plan and stop |
| `flag_ants` | `''` | stations to flag, given as a DP3 baseline selection (e.g. `RS508LBA`, or `RS508LBA;CS013LBA`). Used by `calibrator` and `timesplit` |
| `fill_missing_edges` | `True` | when joining subbands, add empty placeholder subbands up to the observation's frequency limits. Set to `False` if you removed subbands on purpose (e.g. a band edge), otherwise they come back as empty placeholders |
| `userReg` | `''` | DS9 region file to merge into the clean masks (`ddparallel`, `ddserial`) |

### 2.1 Mandatory parameters
PiLL checks these before running anything and stops if one is missing:

| Step type | Mandatory |
|---|---|
| `download` | `output` |
| `setup` | `input`, `output` |
| `calibrator` | `input`, `output` |
| `timesplit` | `input_mss`, `input_h5`, `output` |
| `ddparallel` | `input_list`, `output` |
| `ddserial` | `input`, `input_list`, `output` |
| `quality` | `input` |
| `extract` | `input`, `output`, `extractRegion` |

## 3. Complete example: one observation, calibrator and target
```ini
working_dir = /local/work/<user>/ELAISN1
max_workers = 1
# flag_ants = RS508LBA

steps = setup_cal, setup_tgt, calibrator, timesplit, ddparallel, ddserial

[setup_cal]
type   = setup
input  = /local/work/<user>/ELAISN1/L2067458/uv
output = /local/work/<user>/ELAISN1/L2067458_preprocessed
fix_table = False
tar = False

[setup_tgt]
type   = setup
input  = /local/work/<user>/ELAISN1/L2067612/uv
output = /local/work/<user>/ELAISN1/L2067612_preprocessed
fix_table = False
tar = False

[calibrator]
input  = /local/work/<user>/ELAISN1/L2067458_preprocessed
output = /local/work/<user>/ELAISN1/cal_solutions

[timesplit]
input_mss = /local/work/<user>/ELAISN1/L2067612_preprocessed
input_h5  = /local/work/<user>/ELAISN1/cal_solutions
output    = /local/work/<user>/ELAISN1/timesplit
ateam_clip = CasA,CygA

[ddparallel]
input_list = /local/work/<user>/ELAISN1/timesplit
output     = /local/work/<user>/ELAISN1/ddparallel

[ddserial]
input      = /local/work/<user>/ELAISN1/ddparallel
input_list = /local/work/<user>/ELAISN1/timesplit
output     = /local/work/<user>/ELAISN1/ddserial
```
The chaining rule: each step's `input…` is the previous step's `output`. `ddserial` needs **both** the `ddparallel` output (`input`) and the `timesplit` output (`input_list`).

One can also put each step in its own config file and run them one at a time. That makes it easier to look at the results between steps.

---

## 4. Steps: inputs, parameters, outputs

In the tables, `<output>` is the step's `output` folder and `<wd>` is `working_dir`.

### 4.1 `download`
Downloads MSs from the LTA with `wget` and a macaroon token, and unpacks them.

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `output` * | — | folder to download into |
| `download_file` | — | text file with one download URL per line. If not set, the step does nothing |
| `macaroon_file` | — | file with the macaroon token (the second-to-last line is used) |

**Outputs**
- `<output>/L…_SB…_uv.MS`, unpacked.
- MSs already in `<output>` (or listed in `<wd>/renamed.txt`) are skipped. At most 4 downloads run at once.

### 4.2 `setup`
Pre-processes the raw MSs of one observation (calibrator **or** target):
1. Optionally sets weights and flags raw correlator data.
2. Rescales the flux.
3. Averages to the standard LiLF resolution, optionally demixing A-team sources at the same time.
4. Renames the MSs.
5. Optionally tars them.

Run it once per observation: once for the calibrator, once for the target.

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `input` * | — | folder with the raw MSs (`*MS`). Tar files are **not** unpacked here |
| `output` * | — | folder for the pre-processed MSs (created if missing) |
| `raw_data` | `False` | `True` for raw correlator data that the observatory did not process: DP3 sets the weights from the autocorrelations (`autoweight`) and runs AOFlagger (`LBAdefaultwideband.lua`) |
| `fix_table` | `True` | fix the beam table (`fixbeaminfo`). Only acts on observations from Feb 2013 to Mar 2014, otherwise it does nothing |
| `keep_IS` | `True` | keep international stations. Switched off automatically if none were observed. With IS, data are averaged less (2 s, 32 ch/subband) |
| `backup_full_res` | `False` | move the full-resolution input MSs to `<output>/data-bkp/` instead of deleting them (see warning below) |
| `demix_sources` | `''` | A-team sources to demix, e.g. `[CasA, CygA]`. Empty = no demixing |
| `demix_skymodel` | `''` → `models/demix_all.skymodel` | A-team model for demixing |
| `demix_field_skymodel` | `LOTSS-DR3` | target-field model for demixing: `LOTSS-DR3` (falls back to `GSM` if the field isn't covered), `GSM`, `LOTSS`, `TGSS`, `VLSSR`, `NVSS`, `WENSS`, or a sky-model file |
| `validate` | `False` | check that the input MSs are consistent with each other |
| `tar` | `True` | tar each output MS (`.MS.tar`) and remove the MS. `calibrator` and `timesplit` unpack tars automatically |

Averaging is automatic (`lib_ms.getAvgFactors`):
- **Time:** to 4 s (2 s with IS).
- **Frequency, without IS:** to 8 channels per subband for `LBA_ALL` / `SPARSE` data or below 40 MHz, otherwise to 4 or 5 channels per subband.
- **Frequency, with IS:** to 32 channels per subband.
- Without IS, only Dutch baselines are kept.

**Outputs**
- `<output>/<field>_SB<NNN>.MS`, or `.MS.tar` if `tar = True`. `<field>` is the field code in lower case (e.g. `elais-n1_SB240.MS`). `<NNN>` is the subband number computed from the frequency, so it can differ from the number in the input file name.
- `<output>/data-bkp/` (with `backup_full_res`).
- `<wd>/renamed.txt`: list of processed inputs.
- With demixing: `<wd>/demixfield_lotss.skymodel`, plus `demix_combined.skymodel` and `instrument_demix.parmdb` written inside each input MS.

> **Warning: `setup` changes and removes its input.**
> - It **rescales `DATA` in place** in the input MSs (×10⁻⁴ for data after 19 Mar 2014, ×10⁶ before), and writes `Flux rescaled` to their `HISTORY` so this is done only once.
> - After averaging, it **deletes each input MS**, unless `backup_full_res = True`, in which case it moves it to `<output>/data-bkp/`.
> - If no averaging is needed, it **moves** the input MS to `<output>`.
> - HBA data are deleted.
>
> Keep a copy of the raw data (e.g. the original `.tar` files from the LTA) if you may need it again.

### 4.3 `calibrator`
Direction-independent calibration on the calibrator observation:
1. Joins all subbands into one MS.
2. Scales the data to the theoretical bandpass.
3. Flags (stations, elevation < 15°, AOFlagger).
4. Solves for, in order: polarisation alignment, Faraday rotation, ionosphere (core-station and full), bandpass.

Its solutions are applied to the target by `timesplit`.

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `input` * | — | `setup` output of the **calibrator** (MSs or tars) |
| `output` * | — | folder for the solutions and plots. **Use a new folder**: the first sub-step deletes `*.MS`, `*.h5` and `plots*` in it |
| `skymodel` | `''` (automatic) | calibrator model. Automatic: `models/calib-simple.skymodel` for Dutch data. With IS: `calib-highres.skymodel` for 3C196/3C380, `calib-simple.skymodel` for 3C48/3C147 (any other calibrator with IS needs an explicit `skymodel`, see §8). The calibrator is identified from the MS field name. `calib-simple.skymodel` contains 3C48, 3C147, 3C196, 3C286, 3C287, 3C295 and 3C380 |
| `imaging` | `False` | make images of the calibrator in `<output>/img/` (debugging) |
| `less_aggressive_flag` | `False` | flag the bandpass solutions less strictly (`losoto-flag-lessaggressive.parset`) |
| `develop` | `False` | extra test solutions and plots (`plots-test-*`). With `imaging`, also keeps the temporary folder |
| `use_GNSS` | `False` | GNSS-based TEC/RM pre-correction (`spinifex`). **Experimental**: some parsets it needs are not on this branch (§8) |
| `use_shm` | `False` | let WSClean use `/dev/shm` (debug images only) |
| (global) `flag_ants` | `''` | stations to flag |
| (global) `fill_missing_edges` | `True` | add placeholders for missing subbands at the band edges |

**Outputs (`<output>/`)**
- **Solutions** (read by `timesplit`): `cal-pa.h5`, `cal-fr.h5`, `cal-bp.h5`, `cal-iono-cs.h5`, `cal-iono.h5`.
- **Plots**: `plots-weights/`, `plots-preiono-cs/`, `plots-preiono/`, `plots-pa/`, `plots-fr/`, `plots-iono-cs/`, `plots-iono/`, `plots-bp-sub/`, `plots-bp/`. With `develop`: `plots-test-*`. With `use_GNSS`: `plots-gps-*`, `plots-dtec-finder/`.
- With `imaging`: `img/cal-*.fits`.
- **Temporary**: `<output>.tmp/` (unpacked MSs, `concat_all.MS`, …). Deleted at the end, unless both `develop` and `imaging` are `True`.

Check the bandpass (`plots-bp`) and ionosphere (`plots-iono*`) plots before running `timesplit`.

### 4.4 `timesplit`
Prepares the target for DD calibration:
1. Copies the target subbands.
2. Applies the calibrator solutions: PA, beam, ionosphere, bandpass, and optionally FR.
3. Joins the subbands in frequency, averages to 4 s if needed, and trims the number of channels to a multiple of 48.
4. Flags (stations, elevation < 30°, AOFlagger, bad time stamps).
5. Optionally clips A-team sources.
6. Splits the data into ~1 h chunks (`TC00.MS`, `TC01.MS`, …).

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `input_mss` * | — | `setup` output of the **target** (MSs or tars; tars are unpacked into the same folder). Not modified otherwise: the step works on copies |
| `input_h5` * | — | `calibrator` output folder (`cal-pa.h5`, `cal-bp.h5`, `cal-iono.h5`, `cal-iono-cs.h5`; plus `cal-fr.h5` with `apply_fr`). **Use an absolute path.** If the folder contains subfolders `id<obsid>_-_*3c196/295/380`, the first match is used |
| `output` * | — | folder for the time chunks |
| `ngroups` | `1` | number of frequency groups (`mss/`, or `mss-00/`, `mss-01/`, …) |
| `initc` | `0` | number of the first time chunk |
| `apply_fr` | `False` | also apply the calibrator's Faraday rotation. Usually not needed: `ddparallel` solves FR on the target |
| `no_aoflagger` | `False` | skip AOFlagger (station and elevation flagging still run) |
| `ateam_clip` | `''` | A-team sources to clip, written **without brackets**: `CasA,CygA` (allowed: CasA, CygA, VirA, TauA). Only sources that were **not** demixed (according to the MS history) and are more than 15° away are clipped |
| `use_GNSS` | `False` | apply GNSS TEC/RM solutions from `input_h5`. **Experimental** (§8) |
| (global) `flag_ants` | `''` | stations to flag (e.g. a bad station seen in the calibrator plots) |
| (global) `fill_missing_edges` | `True` | add placeholder subbands up to the observation's frequency limits. Set to **`False`** if you removed subbands from `input_mss` on purpose |

**Outputs**
- `<output>/mss/TC00.MS`, `TC01.MS`, …: calibrated, flagged time chunks of 3584 s. They contain `DATA` and are read by `ddparallel` and `ddserial`. With `ngroups` > 1: `mss-00/`, `mss-01/`, … With IS: `mss-IS/` (see §8).
- `<wd>/plots-weights/`: weight plots.
- The copies of the subbands in `<output>` are deleted at the end.

> The step refuses to start if `<output>/mss*/` already contains MSs (`mss folders exist already`). Use a new `output` folder, or delete the old `mss*` folders, to re-run it.
>
> The A-team clipping can take a long time: ~6 h for two sources on 6 h of LBA data.

### 4.5 `ddparallel`
Direction-dependent self-calibration in a small number of facets:
1. Solves for Faraday rotation (lin→circ).
2. Builds the starting sky model and the facets.
3. Subtracts bright 3C sources outside the field.
4. Runs two self-calibration cycles (DD phases, a calibration "subfield", and in cycle 1 a direction-independent amplitude, "amp-di").
5. Images each cycle in facet mode with WSClean.

The `CORRECTED_DATA` it leaves in the MSs is the starting point for `ddserial`.

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `input_list` * | — | one or more `timesplit` output folders, each with `mss/TC*.MS`. Several observations of the same field: `[/path/obs1_timesplit, /path/obs2_timesplit]` |
| `output` * | — | folder for all products |
| `maxIter` | `2` | number of self-calibration cycles. `ddserial` uses the last one |
| `maxSubIter` | `1` | subfield solve iterations in cycle 0 |
| `start_sourcedb` | `''` (automatic) | starting sky model. Automatic: `LOTSS-DR3` if the field is inside the LoTSS-DR3 coverage (and more facets in cycle 0), otherwise `GSM`. Can also be `GSM`, `LOTSS`, `TGSS`, `VLSSR`, `NVSS`, `WENSS`, `LOTSS-DR3`, or a sky-model file |
| `subfield` | `''` (automatic) | DS9 region (one region) defining the calibration subfield |
| `subfield_min_flux` | `20` | minimum total flux (Jy) of an automatically chosen subfield |
| `remove3c` | `True` | subtract bright 3C sources outside the field in cycle 0. Switched off automatically if the field contains a patch > 50 Jy |
| `fulljones` | `False` | full-Jones instead of diagonal amp-di solutions |
| `min_facets`, `max_facets` | `''` (automatic) | number of facets per cycle, e.g. `[3, 6, 18]`. Automatic: SPARSE/ALL `[3,6,18,…]` / `[10,22,35,…]` (fewer below 30 MHz), OUTER `[2,4,12,…]` / `[8,16,25,…]` |
| `ph_sol_mode` | `phase` | currently not used by the code |
| `develop` | `False` | extra debug images. Keeps the per-patch model columns |
| `use_shm` | `False` | WSClean in `/dev/shm` (switched off automatically for more than 5 MSs) |
| `temp_dir_wsclean` | not set | WSClean temporary folder (`-temp-dir`) |
| (global) `userReg` | `''` | DS9 region to merge into the clean masks |

Antenna sets: `LBA_OUTER`, `LBA_SPARSE_*` and `LBA_ALL` (LOFAR2.0). `LBA_ALL` is treated like SPARSE: same station footprint, same beam size.

**Outputs (`<output>/ddparallel/`)**
- `images/`:
  - `wideDDP-c<c>-MFS-image.fits` and `-image-pb.fits`: one per cycle, flat-noise and primary-beam corrected (see note below);
  - `wideDDP-c<c>-MFS-residual*.fits`;
  - `wideDDP-c<c>-sources*.txt`;
  - `subfield-<c>-MFS-image*.fits`;
  - `wide-sidelobe-MFS-image.fits`.
- `solutions/`:
  - `cal-fr.h5`;
  - `cal-tec-c<c>.h5` (DD phases), `cal-tec-no3c-c<c>.h5`;
  - `cal-tec-sf-c<c>-sc<n>.h5` (subfield);
  - `cal-amp-di.h5` (and `cal-amp-dinorm.h5`);
  - `cal-amp-3C.h5`, `cal-subfield_ampl-c*.h5`;
  - `facetsP-c<c>.reg`, `facets-lr-c<c>.reg`.
- `skymodel/`:
  - `starting.skymodel`, `tgts-c<c>.skymodel`;
  - `patches-c<c>.png` (facet layout), `patches_c<c>.reg`, `subfield.reg`;
  - `wideDDP-c<last>-*-model(-pb,-fpb).fits`: the model used by `ddserial`.
- `plots/`: `plots-fr/`, `plots-tec-c<c>/`, `plots-amp-3C/`, `plots-tec-no3c-c<c>/`, **`plots-amp-di/`**, `plots-tec-sf-c<c>-sc<n>/`.
- `beam.fits`, `beam.reg`: primary-beam mask and region.
- `<output>/img/`: working images. Re-created on a fresh run.
- `<wd>/wsclean_concat_*.MS`: temporary joined MSs for WSClean.

> **Note on the images.** `*-MFS-image.fits` is the flat-noise image (apparent fluxes, uniform noise), which is best for judging calibration and noise. `*-MFS-image-pb.fits` is divided by the primary beam (true fluxes, noise rising towards the edge, blanked where the beam is low), which is best for flux measurements. The signal-to-noise ratio at each position is the same in both.

> **Warning: `ddparallel` modifies the time chunks in place.** It adds columns to the MSs in `<timesplit output>/mss/`, including `CORRECTED_DATA`, `PREPARED_DATA`, `SUBFIELD_DATA`, `CIRC_PHASEDIFF_DATA` and `MODEL_DATA_FR`, and it changes their `FLAG` column. Flags cannot be undone: if a run goes wrong and flags most of the data, re-run `timesplit` before `ddparallel`.

> **Check `plots/plots-amp-di/` after cycle 1.** Values should be close to 1 (roughly 0.3–3). Diverging cells (extreme values, typically at a band edge next to flagged subbands, or on a bad station) are now clipped, but they also mean that part of the data should be flagged or removed.

### 4.6 `ddserial`
Direction-dependent calibration one calibrator at a time:
1. Picks the bright sources (DD calibrators) from the `ddparallel` model.
2. For each calibrator, in order of brightness: shifts the data to it, self-calibrates (phases, and amplitudes if bright enough), and subtracts it.
3. Makes the final wide-field image with all DD solutions applied.
4. Makes the extra science images: low resolution, compact sources subtracted, Stokes V after leakage calibration, and one image per time chunk.

**Inputs**

| Key | Default | Meaning |
|---|---|---|
| `input` * | — | the **`ddparallel` output** folder (the one containing `ddparallel/`) |
| `input_list` * | — | the same `timesplit` output folder(s) given to `ddparallel` (`mss/TC*.MS` with `CORRECTED_DATA`) |
| `output` * | — | folder for all products. **Must differ from `input`** |
| `maxIter` | `1` | number of major cycles (`c00`, …) |
| `min_cal_flux60` | `0.8` | minimum flux (Jy, scaled to 60 MHz) for a source to become a DD calibrator |
| `solve_amp` | `True` | allow amplitude solves for bright calibrators |
| `use_shm_ddcal` | `True` | keep each calibrator's data in `/dev/shm` (RAM) while it is processed. Needs enough free RAM; set `False` on nodes with little memory |
| `use_shm` | `False` | WSClean in `/dev/shm` for the final images |
| `temp_dir` | `''` → `working_dir` | where the large intermediate MSs go (`mss-link/`, `mss-avg/`, `mss-dir/`, `mss-lres/`) |
| `manual_dd_cal` | `''` | DS9 region of an additional, manually chosen calibrator (experimental) |
| `develop` | `False` | extra debug images |
| `target_dir` | `''` | not used |
| (global) `userReg` | `''` | DS9 region to merge into the clean masks |

**Outputs (`<output>/ddserial/`)**
- `init/`: model and last image copied from `ddparallel`.
- `c00/images/`:
  - `wideDDS-c0-MFS-image.fits` and **`wideDDS-c0-MFS-image-pb.fits`: the final image**;
  - `wideDDS-c0-MFS-model/residual/psf`, plus per-channel images;
  - `wideDDS-lres-c0-*`: low resolution;
  - `wideDDS-lressub-c0-*`: low resolution with the compact sources subtracted (diffuse emission);
  - `wideDDS-leak-c0-MFS-I-*`, `-V-*`: Stokes I and V after leakage calibration;
  - `wideDDS-TC<NN>-c0-*`: one low-resolution image per time chunk;
  - `wideDebug-empty-*`: debug.
- `c00/solutions/`:
  - per calibrator: `cal-ph-ddserial*.h5`, `cal-ph1-*.h5`, `cal-amp1-*.h5`, `cal-amp2-*.h5`;
  - `interp.h5`: all directions combined, used for the final image;
  - `facetsS-c0.reg`;
  - `cal-leak.h5`.
- `c00/skymodels/`: `ddcal<NNNN>.reg`, `ddcals-c0.reg` (all DD calibrators, to overlay on the image), `initcat-c0.fits`, `mask-ddcal-c00.*`.
- `c00/plots/`: one folder per calibrator, plus `plots-leak/` and the calibrator-grouping plots.
- `<output>/img/`: working images.
- `<temp_dir>/mss-link/` (links to the input chunks, named `<dataset>_TC<NN>.MS`), `mss-avg/` (8 s averaged copy), `mss-dir/` (one calibrator at a time, or a link to `/dev/shm`), `mss-lres/` (low-resolution copy). **Large.**
- `<wd>/walkers/pipeline-ddserial-<name>.state`: records `input`, `input_list`, `output` and `temp_dir`. If they change, or `mss-avg/` or the output folder disappears, the step's progress is reset automatically.

## Extraction of LBA data:

### Target extraction

> **Status: under porting.** This step has not yet been adapted to the restructured pipeline. Documentation will be added once it is available.

## Development information
Development should flow to the master branch. The master branch is protected, issue a pull request to include your changes.