# Workplan: single forcing file refactor

Status: completed (2026-12-16)

## Goal

Fix the review items from `docs/single_forcing_file_notes.md` / branch
`feature/single-forcing-file`:

1. Do not import `netCDF4` inside a function.
2. Keep `cdo` import lazy (only needed for single-file mode).
3. Remove the manually managed temporary directory and follow meshflow's
   approach for generating a single forcing file.
4. Keep multiple-file mode behavior unchanged.

## Decisions

- `netCDF4` must be imported at module top-level, not inside
  `_merge_forcing_files()`. If the refactor below eliminates direct
  `netCDF4` usage entirely, remove the import instead of leaving it unused.
- `cdo` stays imported inside the CDO helper, with a clear `ImportError`
  message when `settings['forcing_files'] == 'single'`.
- Follow meshflow's single-file workflow: merge the **raw input forcing
  files** with CDO `mergetime(..., returnXArray=...)`, then process the
  merged `xarray.Dataset` once and save the final `SUMMA_forcing.nc` with
  `_save_ds()`. Do not create processed per-file staging files or a
  `tempfile.TemporaryDirectory`.
- No project-owned cache/temp directory is added; CDO/python-cdo handles its
  own internal temporary file (system/CDO temp location).

## Implementation steps

### 1. Imports (`src/summaflow/core.py`)

- Add `import netCDF4` to the third-party import block at the top of the
  file (only if still directly used; otherwise remove direct usage/import).
- Remove `import tempfile` if no longer used anywhere.
- Keep `import cdo` inside the CDO helper with the existing
  `try/except ImportError` message.

### 2. Refactor forcing processing

- Split `_prepare_forcing_dataset()` into:
  - A dataset-processing helper that accepts an already-opened
    `xr.Dataset` (plus `forcing_tz`/`target_tz`) and performs all existing
    preparation: time encoding, `dt_init`, variable rename, unit conversion,
    dim reindex, timezone conversion, spatial dim -> `hru`, `hruId`
    alignment/validation, local/global attributes, `data_step`.
  - A small wrapper for multiple mode that opens one forcing file and calls
    the dataset helper.
- Preserve all existing `hru`/`hruId` validation and `NETCDF4_CLASSIC`
  `int32` handling.
- Ensure error messages that reference the forcing file still work when
  processing a merged dataset (use the list of source files or a merged
  label).

### 3. Replace `_merge_forcing_files()` with meshflow-style CDO merge

- Change `_merge_forcing_files()` to return an `xr.Dataset` using:
  ```python
  cdo.Cdo().mergetime(
      input=<input pattern/path>,
      returnXArray=<raw forcing variable names>,
  )
  ```
- Use raw input variable names from `self.forcing_vars.keys()` for
  `returnXArray` (confirm against installed python-cdo API; names must be
  pre-rename input names).
- Pass a wildcard/glob pattern on the raw input directory, matching
  meshflow's approach and avoiding the previous OS argument-length error
  with 1,828 files. Validate that the pattern matches exactly the sorted
  `self._forcing` files; raise a clear error if inputs span directories or
  unexpected files match.
- Remove the old CDO `mergetime(input=pattern, output=...)` implementation
  and the `netCDF4.Dataset(... 'r+')` `data_step` patch. `data_step` is now
  added by the dataset-processing helper before `_save_ds()`.
- Keep the CDO import lazy inside this helper.

### 4. Update `init_forcing()`

- Remove `tempfile.TemporaryDirectory`, the `temp_dir`/`temp_files` tracking,
  the `try/finally` cleanup, and per-file temp saving in single mode.
- In `single` mode when `save=True`:
  1. Merge raw input files via the CDO helper.
  2. Process the merged dataset once with the dataset helper.
  3. Save directly to `<save_nc_path>/SUMMA_forcing.nc` using `_save_ds()`
     (`unlimited_dims=['time']`, `nc_format='NETCDF4_CLASSIC'`).
  4. Write `SUMMA_forcing.nc` to `forcingFileList.txt`.
- In `multiple` mode:
  - Keep the existing per-file loop, save each processed file, and append
    each filename to `forcingFileList.txt`.
- Keep verbose logging, `save=False` warning, and `return_ds` behavior
  consistent; update docstrings/comments to describe merge-first flow.
- Remove `_forcing_tz` typo leftovers only if not already fixed (already
  fixed in current branch).

### 5. Documentation

- Update docstrings/comments in `core.py` that still describe temporary
  per-file staging or netCDF4 patching.
- Update `docs/single_forcing_file_notes.md` or add a short note
  describing the merge-first/CDO workflow if needed.

## Verification

- [x] `settings['forcing_files']` defaults to `"multiple"`; invalid values
      raise `ValueError`.
- [x] Multiple mode still produces per-file outputs and
      `forcingFileList.txt` unchanged.
- [x] 5-file subset single mode:
  - `time`, `hru` dims, `hruId` (`int32`, attributes order), `data_step`
    present.
  - All forcing variables match concatenated multiple-mode output.
- [x] Full `CAN_01AK006` (1,828 files):
  - No `tempfile`/staging directory created by summaflow.
  - Output `SUMMA_forcing.nc` matches previous verified single-file result
    (17 MB, `time=43848`, `hru=1`, `hruId=72050334`, `data_step=3600`).
  - SUMMA `v4.5.0-exp` 1980-1984 run completes successfully.
- [x] Verify CDO import is only attempted in single mode; multiple mode
      works if `cdo` is unavailable.
- [x] Check edge cases: empty forcing list, inputs in multiple directories,
      directory containing unrelated `.nc` files, missing CDO package.

## Risks / notes

- Merging raw inputs and processing once may increase peak memory compared
  with per-file processing; test with the full dataset and keep xarray
  opening lazy where possible.
- CDO/python-cdo may still create its own temporary output file when
  `returnXArray` is used; that is expected and controlled by system/CDO
  temp settings, not by summaflow.
