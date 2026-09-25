#!/usr/bin/env python3
"""Present-day Earth: sensitivity of the stratosphere to the prescribed ozone.

Reruns the reference Earth case (exocol_config.nml in this directory, surface
albedo fixed at 0.2736) with three ozone profiles and compares each
temperature profile with Clima:

  rcemip  the reference case (RCEMIP analytic profile, shared with konrad)
  clima   Clima's built-in analytic profile (atmos CLIMA/SETUP/ozone.f)
  none    no ozone

Swapping in the Clima profile brings the ExoColumn stratosphere to within
~3.6 K (2 K mean) of Clima between 100 and 5 hPa, against up to 13 K (9 K mean)
with RCEMIP; with no ozone the stratosphere is nearly isothermal at ~160 K.

Needs the default PVER = 70 binary.  Run from anywhere:

    source /opt/intel/oneapi/setvars.sh
    python reference/earth/ozone_sensitivity.py            # ~3 min
    O3_REPLOT=1 python reference/earth/ozone_sensitivity.py  # table from cache
"""
import os
import re
import shutil
import subprocess

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
EXE = os.path.join(ROOT, 'run', 'exocol.exe')
NML = os.path.join(ROOT, 'exocol_config.nml')
OUT = os.path.join(ROOT, 'iofiles', 'exocol_out.nc')
CACHE = os.path.join(HERE, 'ozone_sensitivity.npz')
CLIMA = os.path.join(HERE, 'clima_allout_presentEARTH.tab')

PROFILES = ('rcemip', 'clima', 'none')
MW_O3, MW_AIR = 47.998, 28.97


def read_clima_T(path):
    """Pressure (hPa) and temperature (K) of the last Clima snapshot."""
    with open(path) as f:
        lines = f.readlines()
    start = max(i for i, l in enumerate(lines) if 'TIME=' in l)
    hdr = next(i for i in range(start, len(lines)) if '  J     P ' in lines[i])
    rows = []
    for l in lines[hdr + 1:]:
        s = l.strip()
        if not s or not s[0].isdigit():
            break
        rows.append([float(v) for v in s.split()[:4]])
    rows = np.array(rows)
    return rows[:, 1] * 1013.25, rows[:, 3]


def run_all():
    ref = open(os.path.join(HERE, 'exocol_config.nml')).read()
    saved = open(NML).read() if os.path.isfile(NML) else None
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    res = {}
    try:
        for o3 in PROFILES:
            nml, n = re.subn(r"o3_profile\s*=\s*'\w+'", f"o3_profile      = '{o3}'", ref)
            assert n == 1, 'o3_profile not found in the reference namelist'
            open(NML, 'w').write(nml)
            subprocess.run([EXE], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
            with netCDF4.Dataset(OUT) as d:
                res[o3] = dict(p_hpa=d['pmid'][:] / 100.0, T=d['tmid'][:],
                               o3_vmr=d['o3mmr'][:] * MW_AIR / MW_O3,
                               ts=float(d['ts'][0]))
            print(f'  {o3:7s} Ts = {res[o3]["ts"]:.2f} K')
    finally:
        if saved is not None:
            open(NML, 'w').write(saved)
    np.savez(CACHE, **{f'{k}_{v}': res[k][v] for k in res for v in res[k]})
    return res


def load_cache():
    z = np.load(CACHE)
    return {k: {v: z[f'{k}_{v}'] for v in ('p_hpa', 'T', 'o3_vmr', 'ts')}
            for k in PROFILES}


def interp(p, x, pp):
    o = np.argsort(p)
    return np.interp(np.log(pp), np.log(np.asarray(p)[o]), np.asarray(x)[o])


def main():
    res = load_cache() if os.environ.get('O3_REPLOT') else run_all()
    cp, cT = read_clima_T(CLIMA)
    pp = np.logspace(np.log10(5.0), 2.0, 200)
    print('\n  profile  Ts [K]   cold point [K]   |T - Clima|, 100-5 hPa: max / mean [K]')
    for o3 in PROFILES:
        r = res[o3]
        dT = np.abs(interp(r['p_hpa'], r['T'], pp) - interp(cp, cT, pp))
        print(f'  {o3:7s} {float(r["ts"]):7.2f}   {float(np.min(r["T"])):7.1f}'
              f'          {dT.max():5.1f} / {dT.mean():4.1f}')
    print(f'  Clima cold point: {cT.min():.1f} K')
    levels = (200, 100, 50, 30, 10, 5, 3, 1.5)
    print('\n  p [hPa] ' + ''.join(f'{o3:>9s}' for o3 in PROFILES) + '    Clima')
    for p in levels:
        print(f'  {p:7.1f} ' + ''.join(f'{interp(res[o3]["p_hpa"], res[o3]["T"], p):9.1f}'
                                       for o3 in PROFILES) + f'{interp(cp, cT, p):9.1f}')


if __name__ == '__main__':
    main()
