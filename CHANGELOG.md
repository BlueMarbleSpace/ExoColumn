# Changelog

All notable changes to ExoColumn are documented here. Versions follow
[semantic versioning](https://semver.org): the major version changes when
results change, the minor version when capabilities are added.

## [1.1.0] — 2026-09-25

The version used for three studies: the revised habitable-zone paper
(Haqq-Misra, Wolf & Kopparapu), the ExoColumn cases of the SAMOSA exoMIP, and
the Lazy Modelers stellar-temperature sweep. Adds capabilities only: with
default settings every result is bit-for-bit identical to v1.0.0, including all
published figures and habitable-zone coefficients.

### Added

- `o3_profile = 'clima'`: the analytic ozone profile built into Clima
  (`atmos` `CLIMA/SETUP/ozone.f`), for like-for-like comparisons with Clima.
- `reference/earth/ozone_sensitivity.py`: reruns the present-day Earth case with
  the RCEMIP, Clima and no-ozone profiles and compares each stratosphere with
  Clima (the ozone test in the revised Section 2.1).
- `OPACITY_TMAX` build option (diagnostic): caps the temperature used for every
  opacity-table lookup below ExoRT's 500 K table top. Empty by default (no
  cap). `reference/moist_runaway/` documents the resulting test of the
  post-runaway OLR rise and caches its sweeps.
- `sweep_mode` (`&exocol_sweep`): flux tables over surface temperature, solar
  zenith angle and surface albedo in a single process, for energy-balance-model
  radiation tables.
- `&exocol_nml::variable_ps_rh`: carries sub-saturated water vapour on the
  dry-pressure coordinate when `rh_init < 1` (default off).
- `&exocol_nml::max_model_days`: stops the RCE loop at a set model time.
- `data/exort_extra/` now also ships the 44 blackbody (2000–7200 K) and BT-Settl
  (3050, 5000–7000 K, 5084 K) spectra used by the Lazy Modelers
  stellar-temperature sweep, which are not in the public ExoRT distribution.
  The copy instruction is now `cp -n`, so no ExoRT file is ever replaced.

### Documentation

- `msdist` is documented correctly: the top-of-atmosphere flux scales as
  `1/msdist`, with `msdist` the squared distance ratio.

## [1.0.0] — 2026-08-28

First public release, accompanying Haqq-Misra, Wolf & Kopparapu (submitted to
*The Astrophysical Journal*), *"Validation of Habitable Zone Limits with a New
Radiative-Convective Equilibrium Climate Model"*.

### Model

- One-dimensional radiative–convective equilibrium column coupled to the
  [ExoRT](https://github.com/storyofthewolf/ExoRT) correlated-*k* radiation core
  (`aerad_driver`), which is used without modification. Compile-time settings
  ExoColumn owns (vertical levels, surface gravity) are applied by generating
  local copies of a few ExoRT files at build time.
- Convection: simplified Betts–Miller (default), dry adjustment,
  Manabe–Wetherald, and Zhang–McFarlane schemes, plus a surface-coupled mixed
  layer and a non-deadlocking dry fallback.
- Surface: prognostic slab with a simplified Monin–Obukhov flux scheme
  (resolution-independent 10 m reference height) or a legacy bulk-aerodynamic
  scheme; selectable wet or dry surface.
- Moisture: prognostic water vapour with Newton saturation adjustment and a
  cold-point (Brewer–Dobson) stratospheric cold trap.
- Thermodynamics: native IAPWS-95 water equation of state, the Wagner–Pruß
  saturation curve, the Kasting (1988) non-ideal moist pseudoadiabat, and a
  two-component ideal-gas pseudoadiabat below the triple point.
- CO2: Span & Wagner saturation curve, CO2 condensation for the outer habitable
  zone, and a temperature-dependent CO2 specific heat.
- Runtime options for the H2O continuum (MT_CKD or BPS), host-star spectrum,
  multi-point solar-zenith quadrature, and cold-trap phase.

### Validation and reproducibility

- `reference/` contains eight self-contained cases, each with its data and the
  script that regenerates the corresponding published figure: present-day Earth
  against konrad and Clima; line-by-line OLR benchmarks at both habitable-zone
  edges; inner- and outer-edge limits; multi-stellar boundaries for twelve host
  stars; and habitable-zone boundaries for 0.1, 1, and 5 Earth-mass planets.
- `test/` contains unit tests for the IAPWS-95, steam-adiabat, and CO2 modules.

### Release engineering

- Added `CITATION.cff`, `.zenodo.json`, and this changelog.
- The build no longer hardcodes a machine-specific Intel compiler path: `ifx` is
  taken from `PATH` by default, and the compiler vendor is detected from the
  basename of `USER_FC`, so absolute or versioned `gfortran` paths are now
  classified correctly.
- The `EXORT_ROOT` environment variable overrides the ExoRT location in the
  Python tooling, matching the build's `config.mk` setting.
- `data/exort_extra/` ships the three BT-Settl stellar spectra (2000, 2200 and
  2400 K) that the multi-stellar figures need and that are not yet part of the
  public ExoRT distribution.
