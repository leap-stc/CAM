# YOG neural-net convection scheme — integration notes

Status as of 2026-10-13. This documents the Yuval-O'Gorman (YOG) ML convection
correction as integrated into this sandbox (`cesm3_0_alpha09e`). YOG runs
**additively on top of ZM** (`deep_scheme='ZM'` stays active; YOG's tendency is
added after ZM's own `convect_deep_tend`), using FTorch to call a TorchScript
model.

## Files changed in this directory

| File | Status | What changed |
|---|---|---|
| `yog_intr.F90` | modified | Public interface: `yog_register`, `yog_readnl`, `yog_init`, `yog_tend`, `yog_final`. Calls `zm_ideep::compute_ideep` for CAPE-gated triggering, then the FTorch NN via `nn_interface_cam`. |
| `zm_ideep.F90` | **new file** | Standalone CAPE-trigger routine, derived from `zm_convr.F90`/`zm_conv_intr.F90`, exposing just enough of the real ZM logic (`compute_ideep`) for YOG to use without depending on ZM's full driver. |
| `nn_interface_cam.F90` | modified | FTorch-safe NN interface. Builds the input feature vector, calls the model via `nn_cf_net`, un-normalizes outputs, applies snow-partitioning (`precflx`/`snowflx` via `tprmin`/`tprmax`). |
| `SAM_consts.F90` | modified | SAM physical constants + grid parameters used by the NN interface (`nrf`, `input_ver_dim`, `tbgmin`/`tbgmax`, etc.). |
| `physpkg.F90` (CAM6 driver) | modified | Added the `yog_register`/`yog_init`/`yog_final`/`yog_tend` hooks (`yog_scheme=='on'` gated). |
| `physics/cam7/physpkg.F90` (CAM7 driver) | modified | **Same hooks ported into the CAM7 driver** (2026-09-23) — CAM7 had no YOG hooks at all before this. `yog_tend` sits right after `convect_deep_tend`, same placement as CAM6. The two energy-conservation checks around it use `zero` where the CAM6 driver uses `flx_heat` (CAM7's `tphysbc` has no such variable in scope). |
| `nn_cf_net.F90`, `nn_convection_flux.F90` | **untouched** | These are the FTorch backend (`torch_model_load`/`torch_model_forward` from `FTorch_cesm_interface`). Deliberately never replaced with xlevine's non-FTorch versions (his use plain `netcdf` + hand-rolled matmul) — FTorch must stay in use per explicit instruction. |

## Namelist variables (`user_nl_cam`)

```
yog_scheme     = 'on'                          ! group: conv (phys_control.F90)
yog_nn_weights = '/path/to/..._model.pt'       ! group: yog_params_nl
yog_nn_scale   = '/path/to/..._metadata.nc'    ! group: yog_params_nl
SAM_sounding   = '/path/to/gSAM_Sounding.nc'   ! group: yog_params_nl
```
`USE_FTORCH=TRUE` is required at `case.setup`/`case.build` time — without it,
loading the `.pt` model aborts at runtime.

## Weight file versions

Both converted with `/glade/work/addisus/convection_ftorch_ml/netcdf_to_pt_v3_6layer.py`
(6-layer dense NN; FTorch calls `forward()` on the traced model generically, so
the Fortran side never needs to know the hidden-layer count — only `n_inputs`/
`n_outputs`/`n_features_out`, read from the metadata `.nc` at runtime).

| Config | `nrf` | Inputs | Outputs | Vertical top | Weights source | Converted files |
|---|---|---|---|---|---|---|
| `config_3004` | 49 | 100 | 245 | ~160 hPa | `convection_ftorch_ml/config_3004_..._weights.nc` | `config_3004_..._model.pt` / `_metadata.nc` |
| `config_3017` | **54** | 110 | 270 | **~106 hPa** | `/glade/u/home/xlevine/NN_weights/config_3017_..._weights.nc` | `config_3017_..._model.pt` / `_metadata.nc` |

`nrf` (number of vertical levels the NN operates on, in `SAM_consts.F90`) sizes
everything downstream automatically — the input feature vector is built as
`2*input_ver_dim + 2` (T profile + q profile + landfrac + ps), and outputs are
`5 groups * nrf` — so raising `nrf` from 49 to 54 is what moved the correction's
upper limit from ~160 hPa to ~106 hPa, matching xlevine's
`CAM_FHIST_NNCONV_3017` retrain. No other source file hardcodes the level
count; confirmed by grep before making the change.

## Change history (chronological)

1. **2026-08-20** — Merged xlevine's more advanced `yog_intr.F90` (CAPE-gated
   `zm_ideep` triggering, snow tracking) into the FTorch-enabled CAM6 driver.
   Validated with a 1-day test (`alpha09e_YOG_test1`).
2. **2026-09-18/23** — Same four files (`yog_intr.F90`, `nn_interface_cam.F90`,
   `physpkg.F90`, `zm_ideep.F90`) copied from that case's `SourceMods/src.cam/`
   directly into this sandbox's source tree, then the hooks ported into the
   **CAM7** driver (`physics/cam7/physpkg.F90`) so the `HIST_CAM70%MT` compset
   cases (`ne30_yog.001`, `ne30_yog_tau_ml.001`) could use YOG. Validated with
   a 1-day smoke test, then full 3-year runs (1980-01-01 to 1983-01-01).
3. **2026-10-13** — Pulled in xlevine's `CAM_FHIST_NNCONV_3017` update:
   - `zm_ideep.F90`: `compute_ideep` now also returns `lel` (level of neutral
     buoyancy), already computed internally by `buoyan_dilute` but not
     previously exposed. `yog_intr.F90`'s call site updated to match. This is
     a pure interface addition — `lel` is captured but not used in any
     tendency calculation, so it does not change model output.
   - `SAM_consts.F90`: `nrf` raised from 49 to 54 (see table above). This
     **does** change model behavior (deeper vertical extent of YOG's
     correction) and requires the matching `config_3017` weights file.
   - Most of the rest of xlevine's updated files (`physpkg.F90` in his own
     case, `SAM_consts.F90` comment tweaks) turned out to be either his own
     local debug toggles or cosmetic-only; nothing else was ported.
   - Validated with a 1-day smoke test in an isolated case
     (`ne30_yog_v3017_test.001`) — clean run, no NaN/abort, FTorch model
     loaded with the expected 110/270 dimensions.
4. **2026-10-13** — Re-applied the `capelmt`/`tiedke_add`/`dmpdz` namelist
   wiring in `zm_ideep.F90` (originally added 2026-08/09, then lost when
   xlevine's file was copied over this one on 2026-09-18/23 — see git history
   on `ml-warm-microphysics` commit `c55b85f7` for the first version of this
   fix). All three are now regular module variables read from the `zmconv_nl`
   namelist group in `zm_ideep_readnl` (`zmconv_capelmt`/`zmconv_tiedtke_add`/
   `zmconv_dmpdz`), broadcast via `mpi_bcast`, same pattern as `zmconv_num_cin`
   already used. Defaults unchanged (`capelmt=70`, `tiedke_add=0.5`,
   `dmpdz=-1e-3`), so this is a no-op unless those ZM knobs are explicitly
   overridden in `user_nl_cam`.

## Known open items

- `DP_FLXPRC`/`DP_FLXSNW` are dimensioned `(pcols,pverp)` (interface levels)
  but YOG's `precflx`/`snowflx` are only computed on `pver` mid-levels; the
  top interface slot is left as whatever ZM put there. Inherited as-is from
  xlevine's code, not fixed.
- `config_3017` (`nrf=54`) has only been smoke-tested (1 day), not run for a
  full multi-year integration yet.
- Changes here are uncommitted in the `cam` submodule (detached HEAD at
  `1f985b84` on the `yog-deep-convection` branch's commit).

## Cases built from this sandbox (CAM7, `HIST_CAM70%MT`, ne30pg3, 1980-2083)

| Case | YOG | TAU_ML | Weights | Status |
|---|---|---|---|---|
| `ne30_control.002` | off | off | — | 3-year run complete |
| `ne30_tau_ml.002` | off | on (`emulated`, wchuang `tau_run_10`) | — | 3-year run complete |
| `ne30_yog.001` | on | off | `config_3004` | 3-year run complete |
| `ne30_yog_tau_ml.001` | on | on | `config_3004` + wchuang `tau_run_10` | 3-year run complete |
| `ne30_yog_v3017_test.001` | on | off | `config_3017` | 1-day smoke test only |
