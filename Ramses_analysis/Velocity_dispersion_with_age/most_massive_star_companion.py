"""Most massive star in a RAMSES global sink pickle, and its nearest neighbour.

For the chosen snapshot (default: the last one) this reports
  - the most massive sink (index, mass)
  - its nearest neighbour (index, mass)
  - their separation
  - the two-body orbital elements of the pair: eccentricity, semi-major axis,
    period, and whether it is bound (two-body energy only; other stars ignored).

With --min-mass X it does this for every star with M >= X Msun instead of only the
most massive one (G50 mass-bin edges: 0, 0.1, 0.3, 1, 3, inf Msun; top bin = --min-mass 3,
merged G50 bin used in the paper plots = --min-mass 1).

--sfe F picks the first snapshot where the star formation efficiency reaches F
(a fraction, e.g. 0.03 for 3%). SFE = total sink mass / initial gas mass, as in
velocity_dispersions.pkl; the initial gas mass defaults to the code mass unit (--gas-mass).

The printed table for the chosen snapshot is saved as <name>_snap<N>.pkl in the
output directory (same format as the time-series pickle). The output directory is the
directory you run the script from, unless you set --outdir.

With --time-series it does the same for every snapshot and writes a CSV and a pickle
(dict of numpy arrays keyed by column name, plus a "meta" dict with units).

Pickle layout (raw_stars_full_G50.pkl): numpy recarray, shape (n_snapshots, n_sinks),
fields X,Y,Z (box units, periodic), UX,UY,UZ, M, TIME, ... in code units.
Sinks that have not formed yet have M = 0.

Code units (as in Scripts/Ramses_analysis/multiplicity_fraction.py):
  length 4 pc, velocity 0.18 km/s, time = length/velocity. The mass unit depends on
  the run and is taken from the pickle's file name (raw_stars_full_<RUN>.pkl) using
  MASS_UNIT below (values from velocity_dispersions.pkl); override with --mass-unit.
"""
import argparse
import pickle
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_PKL = HERE.parent / "Raw_pickle_data" / "raw_stars_full_G50.pkl"

# --- constants (cgs) ---
G = 6.67430e-8
MSUN = 1.98847e33
PC = 3.0856775814913673e18
AU = 1.495978707e13
YR = 3.15576e7

# Code mass unit per run [Msun] (= initial gas mass), from velocity_dispersions.pkl
MASS_UNIT = {"G50": 1500.0, "G100": 3000.0, "G125": 3750.0, "G150": 4500.0,
             "G200": 6000.0, "G400": 12000.0}
L_UNIT = 4.0 * PC                       # cm
V_UNIT = 0.18e5                          # cm/s
T_UNIT = L_UNIT / V_UNIT                 # s


def load(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def min_image(d):
    """Minimum-image convention for a periodic unit box."""
    return d - np.round(d)


def pair_properties(pos, vel, m, i, j):
    """Separation and Keplerian elements of sinks i,j. pos [box], vel [code], m [Msun]."""
    dr = min_image(pos[j] - pos[i]) * L_UNIT          # cm
    dv = (vel[j] - vel[i]) * V_UNIT                   # cm/s
    r = np.linalg.norm(dr)
    v2 = dv @ dv
    mu = G * (m[i] + m[j]) * MSUN
    energy = 0.5 * v2 - mu / r                        # specific orbital energy
    h = np.cross(dr, dv)
    e_vec = np.cross(dv, h) / mu - dr / r
    ecc = np.linalg.norm(e_vec)
    a = -mu / (2 * energy)                            # negative if unbound
    period = 2 * np.pi * np.sqrt(a**3 / mu) / YR if energy < 0 else np.nan
    return dict(sep_au=r / AU, ecc=ecc, a_au=a / AU, period_yr=period,
                bound=bool(energy < 0), v_rel_kms=np.sqrt(v2) / 1e5)


def sfe_series(d, munit, gas_mass):
    """SFE at every snapshot: total sink mass / initial gas mass."""
    return d["M"].sum(axis=1) * munit / gas_mass


def run_name(path):
    """'G100' from raw_stars_full_G100.pkl or raw_stars_full_G100_256.pkl, else None."""
    import re
    mt = re.search(r"(G\d+)", Path(path).stem)
    return mt.group(1) if mt else None


def analyse_snapshot(d, k, munit, min_mass=None, gas_mass=None):
    """Rows (one per primary) for snapshot k.

    min_mass=None: primary is the single most massive sink.
    min_mass=X   : every formed sink with M >= X Msun is a primary.
    """
    snap = d[k]
    m = snap["M"] * munit
    formed = np.flatnonzero(m > 0)
    if formed.size < 2:
        return []
    pos = np.column_stack([snap["X"], snap["Y"], snap["Z"]])
    vel = np.column_stack([snap["UX"], snap["UY"], snap["UZ"]])

    if min_mass is None:
        primaries = [formed[np.argmax(m[formed])]]
    else:
        primaries = formed[m[formed] >= min_mass]
        primaries = primaries[np.argsort(-m[primaries])]   # heaviest first

    rows = []
    for i in primaries:
        others = formed[formed != i]
        dist = np.linalg.norm(min_image(pos[others] - pos[i]), axis=1)
        j = others[np.argmin(dist)]
        out = dict(snapshot=k, time_yr=snap["TIME"][i] * T_UNIT / YR,
                   sfe=m.sum() / (munit if gas_mass is None else gas_mass), n_formed=formed.size, primary=int(i), m_primary=m[i],
                   companion=int(j), m_companion=m[j])
        out.update(pair_properties(pos, vel, m, i, j))
        rows.append(out)
    return rows


def save_pickle(rows, path, args, munit):
    """Save rows as a dict of numpy arrays (one entry per row) plus a 'meta' dict."""
    data = {key: np.array([r[key] for r in rows]) for key in rows[0]}
    data["meta"] = dict(
        source=str(args.pickle), run=run_name(args.pickle), min_mass_Msun=args.min_mass,
        sfe_requested=args.sfe, gas_mass_Msun=args.gas_mass,
        mass_unit_Msun=munit, length_unit_pc=L_UNIT / PC, velocity_unit_kms=V_UNIT / 1e5,
        units=dict(time_yr="yr", m_primary="Msun", m_companion="Msun", sep_au="au",
                   a_au="au (negative if unbound)", period_yr="yr (nan if unbound)",
                   v_rel_kms="km/s", ecc="dimensionless",
                   sfe="fraction: total sink mass / gas_mass_Msun"),
        note="primary/companion are sink indices (columns of the source pickle); "
             "e, a, P are two-body values for the primary and its nearest neighbour")
    with open(path, "wb") as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Wrote {path}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pickle", nargs="?", default=DEFAULT_PKL, type=Path)
    p.add_argument("--mass-unit", type=float, default=None,
                   help="code mass unit in Msun (default: from the run name, e.g. G100 -> 3000)")
    when = p.add_mutually_exclusive_group()
    when.add_argument("--snapshot", type=int, default=-1, help="snapshot index (default: last)")
    when.add_argument("--sfe", type=float, default=None,
                      help="use the first snapshot where SFE >= this fraction (e.g. 0.03)")
    p.add_argument("--gas-mass", type=float, default=None,
                   help="initial gas mass in Msun for the SFE (default: the mass unit)")
    p.add_argument("--min-mass", type=float, default=None,
                   help="analyse every star with M >= this (Msun), e.g. 3 for the top "
                        "mass bin, 1 for the merged G50 bin. Default: only the most massive star")
    p.add_argument("--time-series", action="store_true",
                   help="analyse every snapshot and write a CSV and pickle to --outdir")
    p.add_argument("--outdir", type=Path, default=None,
                   help="where to save outputs (default: current working directory)")
    args = p.parse_args()

    run = run_name(args.pickle)
    if args.mass_unit is None:
        if run not in MASS_UNIT:
            p.error(f"no mass unit known for run {run!r} ({args.pickle.name}); "
                    f"pass --mass-unit (known: {', '.join(MASS_UNIT)})")
        args.mass_unit = MASS_UNIT[run]
    if args.gas_mass is None:
        args.gas_mass = args.mass_unit
    munit = args.mass_unit
    print(f"Run {run}: mass unit {munit:g} Msun, initial gas mass {args.gas_mass:g} Msun")
    d = load(args.pickle)
    print(f"Loaded {args.pickle.name}: {d.shape[0]} snapshots x {d.shape[1]} sinks")

    if args.sfe is None:
        k = args.snapshot % d.shape[0]
    else:
        if not 0 < args.sfe < 1:
            p.error("--sfe is a fraction between 0 and 1 (e.g. 0.03 for 3%)")
        sfe = sfe_series(d, munit, args.gas_mass)
        reached = np.flatnonzero(sfe >= args.sfe)
        if reached.size == 0:
            p.error(f"SFE never reaches {args.sfe:g}; maximum is {sfe.max():.4f}")
        k = int(reached[0])
        print(f"First snapshot with SFE >= {args.sfe:g}: {k} (SFE = {sfe[k]:.5f})")
    rows = analyse_snapshot(d, k, munit, args.min_mass, args.gas_mass)
    sel = "most massive star" if args.min_mass is None else f"stars with M >= {args.min_mass:g} Msun"
    if not rows:
        print(f"Snapshot {k}: no {sel} with a neighbour")
    else:
        r0 = rows[0]
        print(f"\nSnapshot {k}  (t = {r0['time_yr']/1e6:.3f} Myr, SFE = {r0['sfe']:.4f}, {r0['n_formed']} sinks formed): {sel}\n")
        hdr = (f"{'sink':>5} {'M [Msun]':>9} | {'nearest':>7} {'M [Msun]':>9} {'sep [au]':>10} "
               f"{'v_rel':>7} {'bound':>5} {'e':>8} {'a [au]':>10} {'P [yr]':>9}")
        print(hdr)
        print("-" * len(hdr))
        for r in rows:
            print(f"{r['primary']:>5} {r['m_primary']:>9.3f} | {r['companion']:>7} "
                  f"{r['m_companion']:>9.3f} {r['sep_au']:>10.2f} {r['v_rel_kms']:>7.2f} "
                  f"{str(r['bound']):>5} {r['ecc']:>8.4f} {r['a_au']:>10.2f} {r['period_yr']:>9.1f}")
        print("(v_rel in km/s; e, a, P are two-body values for the pair; "
              "meaningless when unbound)")

    tag = "" if args.min_mass is None else f"_Mge{args.min_mass:g}"
    outdir = Path.cwd() if args.outdir is None else args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    base = f"most_massive_companion_{args.pickle.stem}{tag}"

    # Save the printed single-snapshot table
    if rows:
        save_pickle(rows, outdir / f"{base}_snap{k}.pkl", args, munit)

    if args.time_series:
        import csv
        rows = [x for n in range(d.shape[0]) for x in analyse_snapshot(d, n, munit, args.min_mass, args.gas_mass)]
        out = outdir / f"{base}.csv"
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {len(rows)} rows to {out}")
        save_pickle(rows, out.with_suffix(".pkl"), args, munit)

if __name__ == "__main__":
    main()
