# Supplementary ExoRT stellar spectra

The spectral energy distributions in this directory are used by studies run with
ExoColumn but are **not yet part of the public
[ExoRT](https://github.com/storyofthewolf/ExoRT) distribution**. They are shipped
here so that this release is self-contained. All are on the 68-band n68equiv
grid, normalized to S0 = 1360 W m⁻², and in the same format as ExoRT's own
`data/solar/*.nc` files (`wav_low`, `wav_high`, `S0`, `solarflux`).

| Files | Made with (ExoRT `tools/`) | Used by |
|-------|----------------------------|---------|
| `btsettl_T{2000,2200,2400}_g4.5_m0.0_n68.nc` | `makeStellarSpectrum_fromSED.py` | habitable-zone paper, Figures 6–8 (`reference/habitablezone/`, `reference/planet_mass/`) |
| `btsettl_T{3050,5084}_g4.5_m0.0_n68.nc` | `makeStellarSpectrum_fromSED.py` | Lazy Modelers stellar-temperature sweep |
| `bt-settl_{5000,5300,5500,5772,6000,6500,7000}_logg4.5_FeH0_n68.nc` | `makeStellarSpectrum_fromSED.py` | Lazy Modelers stellar-temperature sweep |
| `blackbody_{T}K_n68.nc`, T = 2000–7200 K | `makeStellarSpectrum_blackbody.py` | Lazy Modelers stellar-temperature sweep |

BT-Settl spectra are model atmospheres with log g = 4.5 and [Fe/H] = 0.
Blackbody spectra are Planck curves at the stated temperature.

**Copy them into your ExoRT tree before running any of these cases:**

```bash
cp -n data/exort_extra/*.nc "$EXORT_ROOT"/data/solar/     # default EXORT_ROOT=/models/ExoRT
```

This is the only step in ExoColumn that writes into ExoRT. `cp -n` adds new
files and never replaces existing ones, so ExoRT's own spectra, including its
`blackbody_{3000,3400}K_n68.nc`, are left untouched and the read-only policy for
ExoRT is preserved. The SAMOSA cases (3000 K blackbody host) were run with a
regenerated copy of ExoRT's `blackbody_3000K_n68.nc` that differs from the
distributed file by at most 4 × 10⁻⁶ in relative band flux, which is negligible.

The remaining host-star spectra used by these studies (the Sun, the other
BT-Settl stars from 2600 K, and the n84 F-star SED) are already distributed with
ExoRT and require no action. Once these SEDs are merged upstream into ExoRT, this
directory can be removed.
