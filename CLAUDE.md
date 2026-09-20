# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Guiding principles

1. **ExoRT is read-only.** Never modify any file under `/models/ExoRT`.
2. **No duplication.** Before writing a constant, utility, or subroutine, check whether it already exists in ExoRT (`grep -r` in `/models/ExoRT/source`). If it does, `USE` it.
3. **Forward-compatibility.** Couple only to ExoRT's public module interfaces (`aerad_driver`, `physconst_setgas`, etc.), not to implementation internals that may change in a future ExoRT update.

## Build

### Prerequisites — NetCDF-Fortran for ifx

The system NetCDF (`/usr/lib64/gfortran/modules/netcdf.mod`) was compiled with gfortran and is **incompatible with ifx**. You must build and install NetCDF-C and NetCDF-Fortran with ifx before the first build. NetCDF-Fortran is already installed at `/opt/netcdf`. If it ever needs to be rebuilt (suggested install prefix: `/opt/netcdf`):

```bash
source /opt/intel/oneapi/setvars.sh

# 1. NetCDF-C (required by NetCDF-Fortran)
wget https://github.com/Unidata/netcdf-c/archive/refs/tags/v4.9.2.tar.gz
tar xf v4.9.2.tar.gz && cd netcdf-c-4.9.2
CC=icx ./configure --prefix=/opt/netcdf --disable-dap --disable-byterange
make -j$(nproc) && make install && cd ..

# 2. NetCDF-Fortran
wget https://github.com/Unidata/netcdf-fortran/archive/refs/tags/v4.6.1.tar.gz
tar xf v4.6.1.tar.gz && cd netcdf-fortran-4.6.1
FC=ifx CC=icx \
  CPPFLAGS=-I/opt/netcdf/include \
  LDFLAGS=-L/opt/netcdf/lib \
  ./configure --prefix=/opt/netcdf
make -j$(nproc) && make install
```

### Compiling ExoColumn

Activate Intel OneAPI, then build from the `build/` directory:

```bash
source /opt/intel/oneapi/setvars.sh
cd build
make                                                 # NETCDF_ROOT read from config.mk
make clean
```

To use gfortran (e.g. Apple Silicon macOS), the system NetCDF works directly:

```bash
make USER_FC=gfortran
```

### Setting vertical levels

`pver` (number of vertical layers) is compile-time, but owned by ExoColumn — not by ExoRT. At build time, the Makefile reads `/models/ExoRT/source/exoplanet_mod.F90`, substitutes our chosen `PVER`, and writes the result to `src/exoplanet_mod.F90`. The build compiles our local copy; ExoRT's source is never modified.

The same local-copy pattern generates **three** n68equiv source files via `build/patch_exort.py` (the Makefile invokes it at parse time; it replaced the inline single-line `calc_opd` sed because the BPS toggle needs multi-line block insertions). Each patch is keyed to an explicit anchor string and the script exits non-zero (printing `ERROR`, no `PATCH_OK`) if any anchor disappears in a future ExoRT update; the Makefile treats the absence of the `PATCH_OK` sentinel as a hard `$(error ...)`. All three generated files (plus `exoplanet_mod.F90`, `sys_rootdir.F90`) are gitignored:
- **`src/calc_opd_mod.F90`** — (a) the k-coefficient pressure lookup is **clamped at the 10-bar table top** (`pressure = min(log10(pmid), log10pgrid(kc_npress))`). Above its pressure grid ExoRT linearly *extrapolates* k in log10(p), which is unphysical for >10 bar columns (outer-HZ dense-CO2 sweeps) and can produce negative k; the clamp freezes pressure broadening at its 10-bar value for deeper layers while CIA/continuum amagats keep the true `pmid`. Columns below 10 bar are bit-identical. (b) The MT_CKD H₂O self+foreign continuum block is wrapped in `if (.not. use_bps_continuum) … else … endif`; the `else` branch is the **BPS continuum** (see `h2o_continuum` below).
- **`src/radgrid.F90`** — adds the public runtime flag `use_bps_continuum` (default `.false.`) and the BPS filename. The BPS data arrays (`self`/`foreign`/`base_self`/`base_foreign`/`TempCoeff`) were already declared in stock n68equiv `radgrid` (dead declarations until now).
- **`src/initialize_rad_mod_1D.F90`** — conditionally reads `data/continuum/bps_h20_continuum_n68.nc` when `use_bps_continuum` is set.

**BPS continuum (`h2o_continuum`).** ExoRT's modern n68equiv tree applies MT_CKD 3.3 as an 8-point Gauss distribution; the legacy `src.n68h2o` tree carries the BPS (Wolf) continuum — the same continuum used by Kopparapu et al. (2013). `src.n68h2o` is **not** a usable drop-in (it is an older, H₂O-only model: HITRAN-2012, no CO₂/CH₄ line absorption, reduced CIA), so the BPS continuum path is **ported into n68equiv** as a runtime toggle rather than switching trees. `&exocol_nml::h2o_continuum = 'bps'` sets `radgrid::use_bps_continuum` (in `exocol_driver`, after `read_config`, before `initialize_kcoeff`), making the radiation core use the BPS layer-average self+foreign continuum across all 68 bands. Default `'mtckd'` keeps `use_bps_continuum=.false.` → **bit-identical** to all prior results. **Two caveats** when comparing to Kopparapu: (1) BPS here is a per-band layer average vs n68equiv's MT_CKD 8-gpt sub-band treatment; (2) it is paired with HITRAN-2016 lines + the n68equiv k-distribution, not CLIMA's line treatment — so it isolates the *continuum* difference but is a controlled comparison, not an identity.

Default is **70 layers**, **log-spaced** from `p_top` to `ps` (lowest level ~400 m). The near-surface coupling is handled by the surface-coupled mixed layer (`convadj_surface`), so no fine near-surface grid is needed. Override layer count via `config.mk` (`PVER = 80`) or on the command line:

```bash
make PVER=80
```

A `make clean && make PVER=N` is required after changing because every ExoRT static array depends on `pver`. The driver echoes the active value on startup: `pver = N layers (from exoplanet_mod::exo_pver)`.

## Running

The executable must be invoked from the **project root** so ExoRT can resolve its data file paths:

```bash
cd /path/to/ExoColumn
run/exocol.exe
```

Initial conditions are controlled by `&exocol_init::input_file` in `exocol_config.nml`:
- **Empty** (default) → cold start. The column is built from the `&exocol_init` and `&exocol_composition` namelists: log-spaced pressure grid from `p_top` to `ps`, moist adiabat from `ts` capped at `t_strato`, `h2ommr = rh_init · qsat` in the troposphere, well-mixed dry gases. No input file required.
- **Non-empty** (e.g. `'iofiles/exocol_in.nc'`) → read the ExoRT-format NetCDF file (`RTprofile_in.nc` format).

Output: `iofiles/exocol_out.nc` (ExoRT `RTprofile_out.nc` format, compatible with ExoRT plotting tools)

Use ExoRT's `makeColumn.py` script to generate the input file.

## Plotting

After a run, inspect the output with:

```bash
python tools/plot_exocol.py                        # reads/writes iofiles/exocol_out.{nc,pdf}
python tools/plot_exocol.py my_in.nc my_out.pdf    # explicit paths
```

Produces a 4-panel PDF: temperature profile, radiative fluxes, heating rates, water vapour — all on a log-pressure axis. The temperature panel includes the US Standard Atmosphere 1976 (USSA-1976) as a dotted reference line.

## Architecture

ExoColumn is a 1-D radiative-convective equilibrium (RCE) model written in Fortran that directly calls ExoRT's `aerad_driver` subroutine. It does **not** use ExoRT's file-based I/O inside the RCE loop.

```
exocol_driver (PROGRAM)
  └── exocol_config      :: read_config (3 namelists: &exocol_nml, &exocol_init, &exocol_composition)
  └── exocol_mod         :: exocol_init, exocol_setgas, exocol_update_derived
  └── EITHER:
        exocol_coldstart :: cold_start_init  (when input_file = '')
      OR:
        exocol_io        :: read_initial_conditions  +
        exocol_config    :: apply_composition_overrides
  └── ExoRT init sequence:: initialize_kcoeff → initialize_solar → init_ref
                            → init_model_specific → init_planck → initialize_radbuffer
  └── exocol_sweep       :: run_flux_sweep (when sweep_mode; replaces the RCE loop)
  └── exocol_rce_loop    :: run_rce_loop (main iteration)
        ├── exocol_radiation :: exocol_rad_tend → aerad_driver
        ├── exocol_surface   :: compute_surface_fluxes (Monin-Obukhov 'mos' | 'bulk' LE, SH)
        └── exocol_convadj   :: convadj_surface (surface mixed layer) → convadj_sbm
                                → convadj_dry (non-deadlocking fallback)
  └── exocol_io          :: write_output (state + LE, SH, precip, cond_heating)
```

**Analogy to CESM/ExoCAM:**
```
CESM:      exo_radiation_tend → aerad_driver
ExoColumn: exocol_radiation   → aerad_driver
```

### Module responsibilities

- **`exocol_mod`** — Defines the entire column state (all arrays, scalars, and diagnostics `LE_diag`, `SH_diag`, `precip_diag`, `cond_heating`). `USE`d by every other ExoColumn module. `pver`/`pverp` come from ExoRT's compile-time `ppgrid` module (set by `exoplanet_mod::exo_pver`). Call order after init: `exocol_setgas()` → `exocol_update_derived()`.

- **`exocol_radiation`** — Wraps `aerad_driver`. Packages column state into the exact argument list `aerad_driver` expects. Converts heating rates from K/s (raw output) to K/day for the RCE loop.

- **`exocol_surface`** — Surface turbulent fluxes, scheme chosen by `surface_flux`. **`'mos'` (default)**: simplified Monin-Obukhov (Frierson 2006) — potential-temperature/dry-static-energy differences with a neutral drag coefficient `C = κ²/ln²(z_ref/z0)` evaluated at a **fixed 10 m reference height** (`z_flux_ref`), not the lowest model level. Referencing C at 10 m makes the exchange coefficient resolution-independent (it no longer depends on where the bottom level falls) and Earth-magnitude (C ≈ 1e-3); paired with the surface-coupled mixed layer it gives an Earth-like climate (Ts ≈ 288, Bowen ≈ 0.24) on the plain log grid with **no boundary-layer mixing scheme**. **`'bulk'` (legacy)**: fixed-`C_D` bulk aerodynamic in actual temperature (`SH = ρ·cp·C_D·U·(Ts−T_bot)`, `LE = ρ·L(Ts)·C_D·U·(qsat(Ts)−q_bot)`); resolution-dependent, retained for comparison/regression (reproduces the calibrated Ts=288.01). L is phase-aware (`L_v` for `Ts ≥ 273.16 K`, `L_sub` below). Returns the exchange coefficient C. (Historical note: the Frierson K-profile boundary layer + hybrid fine-surface grid were prototyped and **removed** — the troposphere collapse they exhibited was actually the SBM gate, fixed by the dry-convective fallback; see `project_mos_no_bl_result`.)

- **`exocol_coldstart`** — Self-contained initial-condition builder for cold-start runs (when `&exocol_init::input_file = ''`). Builds a log-spaced pressure grid from `p_top` to `ps`, integrates a moist adiabat upward from `ts` (`exocol_convadj::malr`) capped at `t_strato`, sets `h2ommr = rh_init·qsat` in the troposphere (zero above), broadcasts well-mixed dry-gas MMRs (Earth-like defaults overridden by `&exocol_composition`), and computes interface heights from hydrostatic balance. O3 is handled separately via `o3_profile`: `'uniform'` broadcasts the scalar, `'earth'` calls `exocol_ozone::set_earth_o3_profile`, `'none'` zeros it. Sets all surface scalars (`ts`, `coszrs`, albedos, `mwdry_col`, `msdist`) from the namelist. **`cpdry_col` is auto-computed** as the mass-weighted mean `Σ mmr_i·cp_i` from the dry-air composition (using CP_* constants in `exocol_config`); the namelist `cpdry` field is ignored. This ensures correct specific heat for non-Earth compositions (e.g., H₂-dominated atmospheres where cp differs by a factor of ~14). Calls `exocol_update_derived()` internally so the column is fully consistent on return.

- **`exocol_config`** — Reads `exocol_config.nml`. Three optional namelist blocks:
  - **`&exocol_nml`** (runtime physics): `conv_scheme` ∈ {`'dry'`, `'moist'`, `'manabe'`, `'zm'`, `'sbm'`} (default `'sbm'`, the recommended simplified Betts-Miller scheme), `moisture_scheme` ∈ {`'prognostic'`, `'fixed_rh'`, `'off'`}, `o3_profile` ∈ {`'uniform'`, `'earth'`, `'none'`, `'rcemip'`} (default `'uniform'`; see `exocol_ozone`), `wind_speed` (default 5 m/s), `C_D` (default 1.5e-3; legacy `'bulk'` exchange coefficient), `msdist` (default 1.0; **the TOA stellar flux scales as 1/msdist — linearly, not as an inverse square**. Despite the name, `msdist` is the *squared* distance ratio (d/d₀)² in AU²: ExoRT applies it as `sflux_frac = 1./ext_msdist` in `exo_radiation_mod.F90`, and its CAM interface sets `ext_msdist = 1.0/eccf` where `eccf` is already the inverse-square flux factor. For a target instellation *S*, use `msdist = S0/S`, **not** `sqrt(S0/S)`. The startup banner echoes the implied instellation `2*shr_const_scon/msdist` so this can be checked at a glance; a `flux_only` run should give `SWDN(TOA) = S/4` to ~0.1%, the residual being ExoRT's renormalisation of the SED to `shr_const_scon` at `swFluxLimit = 0.999`), `rh_sbm` (default 0.7; SBM reference relative humidity), `surface_flux` ∈ {`'mos'`, `'bulk'`} (default `'mos'`; see `exocol_surface`), `z0_rough` (default 3.21e-5 m; surface roughness used by `'mos'`), `surface_water` (logical, default `.true.` → bit-identical; the wet/ocean surface evaporates at qsat(Ts) giving the latent heat flux LE. `.false.` = dry LAND surface — `exocol_surface::compute_surface_fluxes` forces `LE=0` via its optional `evap_on` argument (sensible heat SH unaffected). Required for a genuinely dry column, e.g. dry CO₂: with the default wet surface the slab loses LE = ρ·L·C·U·qsat(Ts) to "evaporation" that a `moisture_scheme='off'` column then discards — an energy sink that prevents radiative-convective equilibrium. Wired `exocol_config` → `exocol_rce_loop` `evap_on=surface_water`), `latent_heat_mode` ∈ {`'phase_aware'`, `'fixed_vap'`}, `esat_formula` ∈ {`'cc'`, `'steam'`} (default `'cc'`; `'steam'` = Wagner & Pruß 2002 saturation pressure accurate to the 647 K critical point, applied model-wide via the `exocol_convadj::esat` dispatcher), `h2o_eos` ∈ {`'ideal'`, `'nonideal'`} (default `'ideal'`; `'nonideal'` = Kasting 1988 Appendix-A general non-ideal moist pseudoadiabat for the cold-start temperature profile — see `exocol_steam`/`exocol_iapws95` — forces `esat_formula='steam'`, and below the 273.16 K triple point — where the IAPWS-95 liquid–vapour saturation does not exist — uses `exocol_convadj::twocomp_dlnTdlnP`, the two-component ideal-gas pseudoadiabat that carries the vapour heat capacity and saturates per `cold_trap_phase`; with the ice default this is term-for-term CLIMA's `convec.f` sub-freezing block, matching its T(P) to ±0.07 K. The previous textbook-`malr` fallback was ~13–18% too steep at runaway upper-troposphere mixing ratios — its virtual-T factor overshoots at ws ≳ 0.1 — freeze-drying the stratosphere ~2× at Ts = 360–380 K), `h2o_continuum` ∈ {`'mtckd'`, `'bps'`} (default `'mtckd'` → bit-identical; `'bps'` = Wolf BPS layer-average H₂O continuum ported from `src.n68h2o`, for direct Kopparapu et al. 2013 comparison — sets `radgrid::use_bps_continuum`; see the build section above for the two apples-to-apples caveats), `cold_trap_phase` ∈ {`'ice'`, `'liquid'`} (default `'ice'` → bit-identical; sets the saturation phase below the 273.16 K triple point via `exocol_convadj::set_cold_trap_phase`. `'ice'` saturates over ice/sublimation — physical for the cold trap **and** Kopparapu et al. (2013) CLIMA's actual convention (verified in the CLIMA source 2026-06-11: `SATRAT` uses CC with the sublimation latent heat below 273.16 K, and `convec.f` label 13 is the ice-saturated two-component pseudoadiabat = `twocomp_dlnTdlnP`). `'liquid'` saturates over supercooled liquid at all T — the WP curve extrapolated below the triple point in steam mode, or `esat_cc_liq` (CC with L_v) in cc mode — ~2× more cold-trap stratospheric H₂O at 200 K; retained as a sensitivity toggle (previously mislabeled "CLIMA convention"). The cold point is where it matters most; `esat_cc`/`malr` stay pure and unaffected), `coldtrap_dT_offset` (default 0 → bit-identical; when > 0 the cold-start stratospheric humidity is freeze-dried at the adiabat point where T = `t_strato` + offset instead of the exact `t_strato` crossing, and the constant-q region starts there — the T profile itself is unchanged. Purpose: emulate Kopparapu-2013 CLIMA's cold-trap *sampling*, whose tabulated profiles freeze-dry at the last vertical grid level below the 200 K cap, T* = 200.1–205.8 K depending on Ts, inflating their stratospheric H₂O ×1.0–2.1; used by `hz_inner.py`'s panel-(d) profile runs with their measured per-case T*−200. Radiatively negligible: < 0.7 W/m² OLR, < 0.003 Seff), `co2_vmr_total` (default `.false.` → bit-identical; when `.true.`, `co2_vmr` is interpreted as the mole fraction of **total moist air** at every layer — the Kopparapu/CLIMA convention (constant FCO₂, verified in their profiles) — so the cold-start CO₂ dry MMR is enhanced by 1/(1−f_H₂O) per layer. Negligible at the moist-GH end (−0.02 W/m² at Ts = 300 K) but NOT at the runaway end: a Tc-adjacent steam column holds ~200× more absolute CO₂ under this convention, lowering the steam-plateau OLR ~7 W/m² and the runaway Seff from 1.088 to 1.060. The default fixed-inventory convention (constant CO₂/N₂) is the physical choice; the toggle is for apples-to-apples sweeps), `co2_condense` and `cp_co2_tdep` (both default `.false.`; outer-HZ cold-start CO2 condensation + T-dependent cp_CO2 — see `exocol_co2`). `max_model_days` (default −1.0 = unlimited → bit-identical; when > 0 the RCE loop stops after this much model time even if neither convergence path has fired, and returns normally so output is still written. The check sits *after* both convergence tests, so a step that genuinely converges is still reported as converged, and the stop prints its own distinct message rather than the `nmax` warning. Intended for parameter sweeps: outside Earth-like conditions a column routinely reaches a steady state the test never certifies — Path A needs `max|HR| < 0.01` K/day, which a convectively active column never reaches, and Path B's `|⟨TOA⟩| < 0.1` W/m² is held above threshold indefinitely by condensation flicker (observed: a column bit-stable at Ts = 242.59 K with |TOA| = 0.072 for 2500 model days, at both PVER=70 and PVER=200, never converged). Because `exocol_out.nc` is written only after `run_rce_loop` returns, such a run left on a wall-clock limit produces **no output at all** — only its log. Judge the result on the TOA residual rather than on whether the internal test fired.) `exocol_io::read_initial_conditions` copies `cfg_msdist` into `exocol_mod::msdist` after the input file is read (file mode); `exocol_coldstart::cold_start_init` does the equivalent for cold-start mode.
  - **`&exocol_init`** (initial conditions): `input_file` (default `''` → cold start), `ts`, `t_strato`, `p_top`, `rh_init`, `coszrs`, `cpdry` (ignored in cold start — see below), `asdir`, `asdif`, `aldir`, `aldif`. Selects between cold start (when `input_file` is empty) and reading an ExoRT NetCDF (when non-empty). All other fields supply the cold-start initial state and are ignored in file mode. Note: the Fortran namelist variables for `ts`, `coszrs`, `cpdry`, and the four albedos collide with identically-named `exocol_mod` state variables; consumers that need to USE both modules must rename one side (see `exocol_coldstart`).
  - **`variable_ps_rh`** (`&exocol_nml`, default `.false.` → bit-identical): with `variable_ps`, the standard cold-start profile, `rh_init < 1` and `ts > t_strato`, the vapour carried on top of `p_dry` is `rh_init·esat`, not `esat`.
    - Method: the saturated adiabat is integrated exactly as before, then every interface is lowered by `(1−rh_init)·[esat(T) − esat(t_strato)]`.
    - Result: T is unchanged as a function of the non-condensable pressure, dry mass = `p_dry`, `ps = p_dry + rh_init·esat(Ts)` (within 0.03 Pa), and the stratosphere and model top do not move.
    - Tropospheric water becomes `w = ε·rh·esat/(p − rh·esat)`; surface humidity is unchanged from `variable_ps` alone.
    - Why: without it an RH < 1 column holds `(1−rh)·esat(Ts)` of extra dry gas, up to 7× the real dry gas in a 0.05 bar column at 390 K. The naive "surface vapour = rh·esat" is wrong, because `steam_dlnTdlnP_sat` forms Pn = P − esat(T) and clamps it, silently switching to a steam lapse rate in hot, thin columns.
    - Validated 2026-09-15 at PVER = 200 (`run/exocol_sweepts200_psrh.exe`): switch off is bit-identical to `exocol_sweepts200.exe`; switch on is identical at rh = 1; `ps − p_dry = 0.8·esat` exactly at 0.05–20 bar and 250–420 K.
    - Used by HEXTOR `tools/make_radiation_table.py --rh`.
  - **`&exocol_sweep`** (flux-table sweep; see `exocol_sweep`): `sweep_mode` (default `.false.`; forces `flux_only`), `sweep_coszrs`, `sweep_albedo`, `sweep_ts`, `sweep_t_strato`, `sweep_outfile`. The four list variables hold up to `MAX_SWEEP = 64` entries each; unset slots carry the sentinel -1 and are ignored, so a sweep is specified just by listing the wanted values. An entry of `sweep_t_strato` below zero falls back to `&exocol_init::t_strato`; per-entry caps matter at the cold end, where a fixed 200 K stratosphere would sit *above* the surface temperature (`cold_start_init` then builds an isothermal 200 K column over, say, a 180 K surface). Leaving `sweep_ts` unset sweeps only zenith x albedo at `&exocol_init::ts`.
  - **`&exocol_composition`** (dry-air composition + surface pressure): `ps` (Pa) plus per-gas volume mixing ratios `co2_vmr`, `ch4_vmr`, `c2h6_vmr`, `h2_vmr`, `n2_vmr`, `o3_vmr`, `o2_vmr`. **H2O is intentionally excluded** — water vapor is prognostic. Any field left unset (sentinel = -1) is taken from the input file in file mode, or from built-in Earth-like defaults in cold-start mode (N2=0.78, O2=0.21, CO2=4e-4, others=0). In file mode, applied by `apply_composition_overrides()` (called between `read_initial_conditions` and `exocol_setgas`). In cold-start mode, applied directly inside `cold_start_init`. Semantics (file mode):
    - **Per-gas VMR**: when ≥ 0, broadcast as a well-mixed scalar to every layer; when < 0, the input layer profile is kept and uniformly rescaled by `mwdry_in/mwdry_new` to preserve mass.
    - **`mwdry`**: recomputed as `Σ_dry VMR_i · Mw_i`. **`cpdry`** is also recomputed as `Σ mmr_i · cp_i` using the CP_* constants in `exocol_config` (CO2=844, CH4=2220, C2H6=1729, H2=14310, N2=1039, O3=820, O2=919 J/kg/K at ~300 K).
    - **`ps`**: when ≥ 0, `pmid`/`pint`/`pdel` are multiplied by `ps_new/ps_old`, preserving σ-structure.
    - A warning is printed if the resulting dry-air VMRs don't sum to ≈ 1.
  Silently uses defaults if `exocol_config.nml` is absent or any block is missing. Active settings are reported in the startup banner.

- **`exocol_rce_loop`** — Time-marches the column with an adaptive CFL-limited timestep (`dt = cfl_safety · dT_target / max|HR|`, clamped to `[dt_min, dt_max] = [1e-4, 1.0]` days; `dT_target = 1 K`). Each step:
  1. radiation tendency on `tmid`
  2. surface fluxes LE, SH (`exocol_surface`; Monin-Obukhov `'mos'` by default)
  3. slab budget: `ts += dt · (F_net_srf_rad − LE − SH) / (H_slab + dt·4σTs³)` (semi-implicit Planck damping)
  4. bottom-layer sources: `tmid(pver) += dt·SH/(cp·pdel/g)`, `h2ommr(pver) += dt·LE/(L·pdel/g)`
  5. `update_tint`
  6. **convective adjustment.** For `'sbm'`: `convadj_surface` (surface mixed layer) → `convadj_sbm` → `convadj_dry` (non-deadlocking fallback) → `condense` (Newton satadj). For the hard schemes (`dry`/`moist`/`manabe`): **thermodynamic consistency loop** — `convadj` + `condense` iterated together up to `max_inner_phys = 20` times until `condense` removes no vapour (`precip_iter == 0`), then one final `convadj` pass. Either way the column ends up simultaneously lapse-rate stable AND `q ≤ qsat` before each radiation step.
     - **`condense`** is a Newton satadj: `Δq = (q − qsat) / (1 + (L/cp)·dqsat/dT)` where `dqsat/dT = qsat·(1+qsat/ε)·L/(Rv·T²)`. CC convexity guarantees `q_new ≤ qsat(T_new)` in one step per layer. `L = Lvap_T(ts)` (surface temperature, not layer T) balances the surface evap ledger and prevents free `L_fusion` injection for vapor cycling through the ice phase. **No `tau_cond`** — the implicit-Euler relaxation scheme was removed.
     - **`sat_iter_convadj`** iterates the chosen `conv_scheme` until `max|ΔT| < sat_T_tol = 1e-4 K` (capped at `max_sat_iter = 50`).
  6b. **stratospheric cold-point cold trap** (`apply_stratospheric_coldtrap`, prognostic moisture only) — sets stratospheric water vapour by the Brewer-Dobson freeze-drying mechanism: air entering the stratosphere is dehydrated to the saturation mixing ratio at the cold-point tropopause (the level with the minimum saturation mixing ratio qsat(T,p) in the column; not simply the coldest level — without ozone the T-minimum can be in the O2-heated upper atmosphere at very low pressure where qsat is large, but the qsat-minimum is always at the physical cold-point tropopause), and that value is conserved on ascent. Implemented as a **column-wide humidity floor** `h2ommr(k) = max(h2ommr(k), qsat(T_cp))`: freeze-dried air at the cold point is the driest air in the column, so the floor is a no-op in the moist troposphere but fills the otherwise-`q=0` stratosphere (both above the cold point and in the gap between the convective top and the cold point). Without it the stratosphere stays bone-dry (ExoColumn has no vertical moisture transport above the convective top), removing the principal stratospheric LW coolant and producing an unphysically warm stratosphere with a sharp single-layer tropopause where the cold convective top abuts the warm dry layer above. The floor is recomputed each step, so it is self-consistent: a colder cold point → drier stratosphere → less H₂O cooling. Same closure as konrad's `ColdPointCoupling`. After the fix the upper stratosphere matches konrad within ~1.4 K; a residual warm-cold-point bias (~204 K vs konrad's ~197 K) remains and is attributed to ExoRT-n68equiv vs RRTMG core radiation differences.
  7. `update_derived`, `update_zint`

  **Instantaneous TOA noise (~0.35 W/m² mean, ~1.3 W/m² peak near equilibrium) is expected and not a bug.** The mean comes from per-step radiation perturbation (`dt × max|HR| ≈ 0.06 d × 13 K/d ≈ 0.8 K`, OLR sensitivity ~0.5 W/m²/K → ~0.4 W/m²). The peaks come from discrete convective adjustment events, which set an irreducible noise floor of ~0.5–1.3 W/m² independent of `dT_target`. Only the 100-day mean must be < 0.1 W/m² for Path B.

  Two convergence paths: **Path A** (radiative equilibrium): `max|LWHR+SWHR| < 0.01 K/day` AND `|TOA net flux| < 0.1 W/m²`. **Path B** (profile stability): time-mean quantities over 100-day windows must satisfy `max|Δtmid| < 1.0 K` AND `|ΔTs| < 0.02 K` AND `max|Δh2ommr| < 5e-4 kg/kg` AND `|⟨TOA⟩| < 0.1 W/m²`. With `dT_target = 1 K`, the observed ΔTs_win at convergence is typically 0.003–0.007 K and ΔTpro < 0.04 K — well inside the tolerances. The `'fixed_rh'` and `'off'` moisture schemes are legacy code paths preserved for diagnostics (`fixed_rh` retains the historical RH relaxation closure with `tau_relax = 50 days`).

- **`exocol_sweep`** — Flux sweep over surface temperature x solar zenith angle x surface albedo, for building EBM radiation lookup tables. Activated by `&exocol_sweep::sweep_mode` (which forces `flux_only`); writes a plain-text record per combination to `sweep_outfile`. The point is to pay the ExoRT initialisation once: neither the zenith angle nor the surface albedo feeds back on the cold-start profile, so the inner (zenith x albedo) block reuses a single column at ~0.05 s per `aerad_driver` call against ~1.6 s of fixed init; the optional outer `sweep_ts` loop does rebuild the column (`cold_start_init`) but stays in the same process, so a whole temperature axis costs one initialisation. That matters more than the arithmetic suggests — a single-point run carries a ~240 MB working set, and repaying it per grid point makes a large table memory-bandwidth bound rather than compute bound. Verified bit-identical to one-process-per-temperature over 2200 records. Consumed by HEXTOR's `tools/make_radiation_table.py`. **Throughput note:** on the 6-core-plus-hyperthreading Xeon here the sweep saturates at ~38 records/s with 3-4 concurrent processes and *degrades* past that (12 concurrent measured 9 records/s, worse than one process) — parallelise by physical core, not logical CPU.

- **`exocol_ozone`** — Provides `set_earth_o3_profile(pmid, mwdry, o3mmr)`, which interpolates a 15-point tabulated mid-latitude climatological O3 profile (Anderson et al. 1986 / SPARC, 1000–0.1 hPa) onto the model pressure grid and returns mass mixing ratios. Interpolation is linear in log(p) with clamping at table boundaries. Called by `exocol_coldstart` and `exocol_config::apply_composition_overrides` when `o3_profile = 'earth'`. Has no dependency on `exocol_config` (avoids circular USE). `aldir`/`aldif` in ExoRT are near-IR **solar** band albedos (0.7–5 μm), not thermal LW emissivity controls — the surface emits as a near-blackbody regardless of these values.

- **`exocol_convadj`** — Five convection schemes selectable via `conv_scheme`, plus two always-on helpers used with `'sbm'` (`convadj_surface`, the surface-coupled mixed layer; and `convadj_dry` reused as a non-deadlocking fallback). The pairwise schemes (`dry`, `moist`, `manabe`, `zm`) operate purely on atmosphere-atmosphere pairs and conserve `cp·T·Δp` in each adjusted pair. The `'moist'` and `'manabe'` schemes also mix `h2ommr` in adjusted pairs. `sbm` is a whole-column scheme (see below).
  - **`convadj_surface`** (surface mixed layer): a **slab-rooted** dry convective adjustment — the slab (Ts, heat capacity `H_slab`) is the bottom node of a dry adjustment over a **fixed pressure depth** (`dp_surf_mix ≈ 150 hPa`). Super-adiabatic near-surface layers are mixed toward the dry adiabat rooted at Ts; the slab↔bottom pair conserves `H_slab·Ts + Σcp·T·Δp/g` (the slab is debited — this **is** the convective surface sensible flux, the RCE-appropriate replacement for a boundary-layer scheme). It is a **no-op on a stable surface layer** (e.g. the `'bulk'` reference, where θ_bottom > θ_surf), so it does not disturb that equilibrium. Run before `convadj_sbm` so SBM lifts its moist adiabat from a bottom layer coupled to Ts. Resolution-independent (fixed pressure depth). Gated by `use_surf_couple` in `exocol_rce_loop`.
  - **Non-deadlocking dry fallback**: SBM gates off when the column is net-subsaturated (`Σ(q−q_ref) ≤ 0`) — in a 1-D column at a long timestep that gate is a *trap* (the free troposphere dries, radiatively cools, and cannot recover → cold-dry collapse). The RCE loop therefore calls `convadj_dry` after `convadj_sbm`: it fires only on dry-superadiabatic layers (a **no-op on the moist-adiabatic reference**, so `'bulk'` Ts=288.02 is preserved bit-for-bit) and keeps the column convectively coupled when SBM is gated off, preventing the collapse. Gated by `use_dry_fallback`. This is the fix that made the prototype Frierson boundary layer unnecessary (the collapse was the gate, not the absence of BL mixing).
  - `'dry'`: potential-temperature stability criterion; q mixed fully (mass-weighted) when a pair is adjusted.
  - `'moist'`: rh-weighted local lapse rate `Γ_eff = rh·Γm + (1−rh)·Γd` where `rh = q/qsat` and `Γm = malr(T̄, p̄)` (saturated moist adiabat, phase-aware L). q-mixing is also rh-weighted: saturated pairs homogenize q; subsaturated pairs adjust only T.
  - `'manabe'`: fixed 6.5 K/km lapse rate (Manabe-Wetherald 1967); q mixed fully (mass-weighted).
  - `'zm'`: Zhang-McFarlane soft adjustment (Zhang & McFarlane 1995, consistent with ExoCAM). For each unstable pair, the full moist-adiabatic correction is computed but only a fraction `f = 1 − exp(−dt/τ_conv)` is applied. With ExoColumn's default `τ_conv = 3600 s` (the CAM ZM closure uses 7200 s), each step removes ~75% of the instability near equilibrium (dt ≈ 0.06 d) vs ~100% during fast transients (dt >> τ_conv). This smooths discrete convective temperature jumps and reduces TOA flux noise by ~5–10×. Namelist parameters `tau_conv` [s] (default 3600) and `cape_trigger` [J/kg] (default 0, disabled) are set in `&exocol_nml`. The RCE loop applies one soft pass then condensation then one hard cleanup pass (f=1) per outer step — no inner iteration for the soft pass. `compute_cape` (public from `exocol_convadj`) returns surface-parcel CAPE [J/kg] and is used internally for the trigger check.
  - `'sbm'`: simplified Betts-Miller (Frierson 2007), **recommended for moist Earth-like columns**. A whole-column scheme: relaxes T toward the moist adiabat lifted from the lowest level (parcel base = `tmid(pver)`), and — when `moisture_scheme='prognostic'` — q toward `rh_sbm·qsat(T_ref)` (`rh_sbm` default 0.7), over relaxation fraction `α = min(dt/τ_conv, 1)`. Unlike `moist`/`zm`, the **temperature target is the pure moist adiabat regardless of environmental RH** (RH enters only via the moisture target) — this fixes the too-steep lower-troposphere lapse rate and dry-aloft problem of the rh-weighted schemes (q no longer collapses to 0 above the boundary layer). Energy is conserved exactly by a single reference-temperature shift `dT_shift = (Σcp(T_ref−T)Δp/g − L·Σ(q−q_ref)Δp/g)/(cp·ΣΔp/g)`, so column enthalpy gain equals latent heat of precipitated water; water is conserved (`precip = α·Σ(q−q_ref)Δp/g`). `L = Lvap_T(ts)` matches the surface evap ledger. Cloud top = highest contiguous buoyant level (`T_ref ≥ T_env`); above it the column is left to radiative equilibrium. When the column is net subsaturated vs the reference (`Σ(q−q_ref) ≤ 0`) the SBM step itself makes no change, but the **non-deadlocking dry fallback** (`convadj_dry`, see above) then keeps the column convectively coupled so it cannot collapse cold-and-dry. At equilibrium `dt ≥ τ_conv` so `α→1` (hard adjustment to the moist adiabat — equivalent to konrad's `HardAdjustment`+`MoistLapseRate`); `α<1` during transients smooths TOA noise. Per outer step the RCE loop runs `convadj_surface` → `convadj_sbm` → `convadj_dry` → a `condense` (Newton satadj) mop-up for any residual stratiform supersaturation.

  `esat_cc(T)` is phase-aware (Clausius-Clapeyron with L_v above 0 °C, L_sub below; continuous at 273.16 K). Saturation vapour pressure is dispatched model-wide through `esat(T)` (set once at init via `set_esat_mode` from `&exocol_nml::esat_formula`): `'cc'` (default) returns `esat_cc`, `'steam'` returns the Wagner-Pruß `iapws95_psat_aux`. The non-pure `esat()` replaces `esat_cc` at every non-pure call site (condensation, the convective schemes, surface fluxes, cold-start); the **pure** functions `esat_cc` and `malr` are left untouched so the lapse-rate path stays pure and the default (`'cc'`) run is **bit-for-bit identical** to the historical behaviour (verified: the Earth RCE gives Ts=287.838… with and without these changes). `Lvap_T(T)` returns the phase-appropriate latent heat and is reused by `exocol_surface` and the condensation step. `compute_tint_interp(tmid, pint, nv, tint)` fills `tint(1:nv)` by log-pressure interpolation/extrapolation and is the single canonical implementation used by all three schemes and by `exocol_rce_loop::update_tint`.

- **`exocol_iapws95`** — Native Fortran port of the IAPWS-95 formulation for ordinary water (Wagner & Pruß 2002; IAPWS R6-95). Self-contained: carries the full canonical coefficient tables (ideal-gas `phi0` + the 56-term residual `phir` — polynomial, exponential, Gaussian, and the two non-analytic critical terms) with all δ/τ derivatives, the Table-3 property chain (`P`, `s`, `h`, `u`, `cv`, `cp`, speed of sound, isobaric expansivity, `Z`), a bracketed/safeguarded density solver `iapws95_PT(P,T,phase)`, a Maxwell-construction saturation solver `iapws95_sat(T)` (Wagner-Pruß 1992 auxiliary equations as initial guess), and a fast analytic `iapws95_psat_aux(T)`. No external data file. Validated point-by-point against the reference `iapws` Python package (single-phase props ~1e-13, saturation curve ~1e-9; `test/test_iapws95.F90` + `tools/check_iapws95.py`). The speed-of-sound `sqrt` is guarded so the EOS never raises a floating-invalid under `-fpe0`, even for out-of-range (e.g. sub-triple-point) states the solver may transiently probe.

- **`exocol_co2`** — CO2 condensation thermodynamics for the outer-HZ (maximum greenhouse) case: `psat_co2(T)` (Span & Wagner 1996 auxiliary equations, sublimation + liquid-vapour branches — the modern replacement for Kasting's Fanale et al. 1982 fits), `tsat_co2(p)` (bisection inverse / CO2 frost point), and `cp_co2(T)` (statistical-mechanics ideal-gas cp: 7/2 R + Einstein vibrational terms; matches NIST-JANAF to <0.5% over 150–650 K).  Self-contained (shr kinds/constants only).  Validated by `test/test_co2.F90` (triple point, 1-atm dry-ice point, critical point, JANAF cp anchors).  Consumed by `exocol_coldstart` under two `&exocol_nml` switches, **both default `.false.` (validated Earth/IHZ results bit-identical)**: `co2_condense` pins the standard cold-start adiabat to the CO2 saturation curve wherever it would supersaturate in CO2 (Kasting 1991; T(k) = max(T_adiabat, Tsat_CO2(vmr_co2·p), t_strato); CO2 stays well-mixed, CO2 clouds neglected — as in CLIMA), and `cp_co2_tdep` evaluates the CO2 share of cpdry at the local temperature inside the adiabat integration (Kopparapu 2013's Shomate update; `cpdry_col` itself stays constant).  NOTE: in `exocol_coldstart` the function must be imported renamed (`cp_co2_of_T => cp_co2`) because Fortran's case-insensitive names collide with the `CP_CO2` constant from `exocol_config`.  Reference case: `reference/max_greenhouse/` (Kopparapu 2013 §3.3 / Fig. 5 analogue; see its README for the diagnosed ExoRT-vs-CLIMA dense-CO2 radiation offsets and the >10-bar clamped-broadening caveat).  Result: maximum greenhouse Seff = 0.395 at pCO2 = 8.9 bar → d = 1.59 AU (Kopparapu: 0.337 at ~7 bar → 1.70 AU; both radiation offsets push our Seff high, so ours is the conservative bound).

- **`exocol_steam`** — Kasting (1988) Appendix-A general **non-ideal** moist pseudoadiabat, built on `exocol_iapws95`. `steam_dlnTdlnP_sat(T,P,Rd,cpdry)` assembles eq. A4 (`d ln αv/d ln T` from β, the saturated vapour/liquid entropies and their saturation-curve T-derivatives) then A5 (`d ln P/d ln T`) — carrying the heat capacity of **both** components, so it recovers the pure-steam saturated adiabat as `Pn→0` and the dilute textbook moist adiabat as `αv→0`. `steam_dlnTdlnP_dry(T,P,αv,Rd,cpdry)` is the unsaturated (constant-composition runaway-base) branch A11/A12 with the real-gas steam term `Cp/[P(∂V/∂T)p]` evaluated at the vapour partial state. Saturation-curve derivatives are central finite differences of `iapws95_sat(T±δT)` (the modern stand-in for Kasting's 5° steam-table differencing). Validated against an independent Python reimplementation (~1e-9) and against Kasting's ideal-gas analogs A7/A8 — agreement <0.3% where steam is near-ideal (≈300 K), diverging to tens of % approaching the critical point (`test/test_steam_adiabat.F90` + `tools/check_steam_adiabat.py`). Used by `exocol_coldstart` only when `h2o_eos='nonideal'`; below the 273.16 K triple point (no liquid-vapour saturation) the cold-start integration switches to `exocol_convadj::twocomp_dlnTdlnP` — the two-component **ideal-gas** pseudoadiabat (entropy budget with the Kirchhoff cancellation of the condensate heat capacity; β and the consistent effective L from finite differences of the `esat` dispatcher, vapour cp = `SHR_CONST_CPWV`). It matches `steam_dlnTdlnP_sat` to 0.03–0.45% across the 274–360 K overlap and, with the ice `cold_trap_phase` default, is term-for-term the sub-freezing moist adiabat of Kopparapu's CLIMA (`convec.f` label 13). (Historical: the textbook-`malr` fallback used before 2026-06-11 was ~13–18% too steep at high ws — virtual-T overshoot — drying the hot-case stratospheres ~2×.)

- **`exocol_io`** — NetCDF I/O using the Fortran 90 interface. Validates `pver`/`pverp` dimensions against compile-time constants on read. Output includes the column state plus diagnostics: `LE`, `SH` (W/m²), `precip` (mm/day), `cond_heating(pver)` (K/day from the final step's condensation).

- **`exocol_driver`** — Top-level `PROGRAM`. Reads namelists, branches on `cfg_input_file` to either cold-start (`exocol_coldstart::cold_start_init`) or file-read (`exocol_io::read_initial_conditions` + `exocol_config::apply_composition_overrides`), owns the ExoRT init sequence (mirrors `ExoRT/source/src.main/main.F90`), runs the RCE loop, writes output.

### ExoRT dependency

ExoRT source lives at `/models/ExoRT`. The Makefile compiles:
- `source/src.misc/` — shared utilities (kinds, constants, shr_*)
- `source/src.main/` — core radiation routines including `aerad_driver`
- `source/src.n68equiv/` — 68-band correlated-k spectral tables (recommended for terrestrial planets)

The key ExoRT files for understanding the `aerad_driver` interface are:
- `source/src.main/exo_radiation_mod.F90` — defines `aerad_driver`
- `source/src.main/exo_radiation_tend.F90` — CESM wrapper (the model for `exocol_radiation`)
- `source/exoplanet_mod.F90` — sets `exo_pver`, `exo_g`, solar spectrum selector

### Array indexing convention

Index 1 = TOA (top of atmosphere), index `pver`/`pverp` = surface. Midpoint arrays have size `pver`; interface arrays have size `pverp = pver + 1`.

### Derived pressure arrays

`pdeldry` and `pintdry` must be recomputed via `exocol_update_derived()` any time `pdel`, `pint`, or `h2ommr` change. These are not read from the input file; they are derived from wet quantities using `pdeldry(k) = pdel(k) * (1 - h2ommr(k))`.

### Surface energy balance

`ts` is prognostic and the slab budget includes turbulent fluxes (semi-implicit Planck damping):

```
ts ← ts + dt · (F_net_srf_rad − LE − SH) / (H_slab + dt·4σTs³)
H_slab = rho_w · cp_w · dz_slab = 1026 · 4000 · dz_slab   (dz_slab default 10 m → 4.1×10⁷ J/m²/K)
```

`F_net_srf_rad = (SWDN − SWUP) + (LWDN − LWUP)` at the surface interface. `LE` and `SH` are the `exocol_surface` fluxes (Monin-Obukhov `'mos'` by default), applied as bottom-layer sources for `tmid(pver)` and `h2ommr(pver)`; the latent enthalpy enters the column as condensation heat where the vapor later saturates. In addition, `convadj_surface` carries a **convective surface sensible flux** (it warms the sub-cloud layer toward Ts, debiting the slab by exactly the enthalpy gained — energy-conserving); that flux is folded into the `SH` diagnostic so the reported budget `F_srf_rad − LE − SH ≈ 0` closes.

After updating `tmid` and `ts`, `tint(pverp)` is pinned to `ts` in `update_tint`. The standalone convadj schemes (`dry`/`moist`/`manabe`/`zm`/`sbm`) operate purely on interior atmosphere-atmosphere pairs; the slab↔bottom coupling is done **only** by `convadj_surface`, which debits the slab for the enthalpy it adds to the bottom layer so column energy is conserved.

### Moisture and energy conservation

With `moisture_scheme = 'prognostic'` the column conserves moist static energy in steady state: column-integrated `F_TOA − F_net_srf_rad + LE + SH = 0`. Mass-balanced steady state requires surface evaporation rate = column precipitation rate (verified diagnostically by comparing `LE/L_v` to `precip_diag`).
