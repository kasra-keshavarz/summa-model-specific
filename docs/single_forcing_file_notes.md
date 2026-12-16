# Single forcing file implementation notes (summaflow)

Date: 2026-12-15

## Context

- SUMMA version in use: `v4.5.0-exp` (detached tag commit `5a5f12ed`) in `~/github-repos/summa`.
- SUMMA `get_vlines` in `build/source/hookup/ascii_util.f90` allocates `tempArray(1000)` and overflows when `forcingFileList.txt` has more than 1,000 lines. The `CAN_01AK006` 1980–1984 forcing list has 1,828 files.
- We do not modify SUMMA code. Workaround: make summaflow aggregate forcing into one file by default configurable option.
- Earlier model-instance fixes are still in place in `~/CAN_01AK006/models/summa`:
  - `settings/SUMMA/fileManager.txt` paths were corrected from the stale `.../github-repos/model-agnostic-framework-publication/5-outputs/CAN_01AK006/...` path to `/home/kasra.keshavarz1/CAN_01AK006/models/summa/...`.
  - Forcing files were manually converted to `hru` dimension and given `hruId = 72050334`.
  - Note: regenerating with summaflow will now also produce the correct `hru` dimension and `hruId`.

## Branch / commit

Repository: `~/github-repos/summaflow`

- Branch: `feature/single-forcing-file`
- Commit: `5a56598` — `Add single forcing file aggregation via CDO`
- Pre-existing untracked `src/summaflow/core-Copy1.py` was left untouched.

## Files changed

### `pyproject.toml`

Added dependency:

```toml
"cdo>=1.5.6",
```

### `src/summaflow/core.py`

1. Added setting option:
   ```python
   settings["forcing_files"] = "multiple"  # default
   # or
   settings["forcing_files"] = "single"
   ```
   - Validated in `SUMMAWorkflow.__init__`; invalid values raise `ValueError`.
   - Documented in the `settings` docstring.

2. Refactored per-file forcing preparation into `_prepare_forcing_dataset()`.

3. SUMMA v4.5.0-exp compatibility fixes:
   - Renamed the forcing spatial dimension to `hru` (from previously hardcoded `subbasin`), using `self.dims['hru']` (defaults to `hru`).
   - Added `hruId` variable on the `hru` dimension, aligned with `attributes.nc` HRU order.
   - `hruId` is stored as `int32` because files are saved with `NETCDF4_CLASSIC` (which does not support `int64`); SUMMA reads it correctly.

4. Single-file aggregation:
   - Follows meshflow's approach: merges the raw input forcing files with CDO
     `mergetime` via `python-cdo` and returns an `xarray.Dataset`:
     ```python
     cdo.Cdo().mergetime(
         input="<input_dir>/*.nc*",
         returnXArray=[...raw forcing variable names...],
     )
     ```
   - Uses a wildcard input pattern because passing all 1,828 filenames directly exceeded the shell/OS argument length limit (`OSError: [Errno 7] Argument list too long`).
   - Validates that all input files are in one directory and that the wildcard matches exactly the requested forcing files.
   - Processes the merged dataset once (variable rename, units, timezone, `hru` dimension, `hruId` alignment, attributes, `data_step`) and saves `SUMMA_forcing.nc` directly with `_save_ds()`.
   - No `TemporaryDirectory` or per-file staging files are created; python-cdo manages its own temporary output file internally.
   - `netCDF4` is not imported inside `_merge_forcing_files()`; the direct
     `netCDF4` patch for `data_step` was removed, and the `cdo` import
     remains lazy inside the merge helper.
   - Writes `forcingFileList.txt` containing exactly:
     ```text
     SUMMA_forcing.nc
     ```
   - Multiple mode behavior remains the existing per-file output behavior.

5. Fixed a small typo in `init_forcing`: `_forzing_tz` -> `_forcing_tz`.

## Verification performed

### 5-file subset test

Used the first 5 raw `CAN_01AK006` EASYMORE forcing files.

- Multiple mode: 5 files produced; each has `time`/`hru`, `hruId = [72050334]`, `data_step = 3600`.
- Single mode: one `SUMMA_forcing.nc` produced; 109 hourly timesteps; same `hruId` and `data_step`.
- Compared all 7 forcing variables between single file and concatenated multiple files across all 109 steps: values match exactly.
- Ran SUMMA `v4.5.0-exp` on the 5-file single output: completed successfully (exit 0).

### Full CAN_01AK006 test

Generated with `settings["forcing_files"] = "single"` in `/tmp/opencode/summaflow_full_single`.

- Output: one 17 MB `forcing/SUMMA/SUMMA_forcing.nc`.
- Dimensions: `time = UNLIMITED (43848 currently)`, `hru = 1`.
- Contains `hruId(hru) = 72050334`, `data_step = 3600`, and all 7 forcing variables.
- `forcingFileList.txt` has one line: `SUMMA_forcing.nc`.
- SUMMA `v4.5.0-exp` full 1980-01-01 00:00 through 1984-12-31 23:00 simulation completed successfully:
  ```text
  elapsed time = 23.41900 s
  FORTRAN STOP: finished simulation successfully.
  ```
- Produced `run_day.nc` and `run_timestep.nc` in the temp model output directory.

### Validation tests

- `settings["forcing_files"]` defaults to `"multiple"`.
- Invalid values raise a clear `ValueError`.

## Important follow-up notes for tomorrow

1. **Installed summaflow copy used by orchestrator is not updated automatically.**
   The orchestrator logs showed it uses:
   `~/virtual-envs/maf-paper/lib/python3.11/site-packages/summaflow`
   which is a separate installed copy, not an editable link to `~/github-repos/summaflow`.
   Reinstall/point the env to this branch before running orchestration, for example:
   ```bash
   ~/virtual-envs/maf-paper/bin/pip install -e ~/github-repos/summaflow
   ```
   (or reinstall with your usual package setup).

2. **Set the option for the experiment.**
   Add to the summaflow config JSON:
   ```json
   "settings": {
       ...
       "forcing_files": "single"
   }
   ```
   Default remains `"multiple"` for backward compatibility.

3. **Path mismatch in the publication JSON.**
   `/home/kasra.keshavarz1/github-repos/model-agnostic-framework-publication/3-model-specific/CAN_01AK006/summa.json`
   currently still contains paths under `.../github-repos/model-agnostic-framework-publication/5-outputs/CAN_01AK006/...`, which does not exist locally. For the test I copied the JSON to `/tmp` and rewrote that prefix to `/home/kasra.keshavarz1/CAN_01AK006/`. Update config paths or orchestration outputs accordingly before running locally.

4. **SUMMA repo state.**
   `~/github-repos/summa` is currently on tag `v4.5.0-exp` (detached HEAD `5a5f12ed`), built cleanly with no local source changes. `models/summa/summa.exe` was replaced with the `v4.5.0-exp` build.

5. Test artifacts/scripts are under `/tmp/opencode/` (temporary, may not persist):
   - `test_summaflow_forcing.py`
   - `test_summaflow_full_single.py`
   - `summaflow_full_single/` test model output
   - logs: `test_summaflow_full_single.log`, `summa_full_single_test.log`
