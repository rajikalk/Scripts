"""Time tracks of the stars that END the run above a mass cut (default 3 Msun) in a RAMSES global
sink pickle (raw_stars_full_<RUN>.pkl, recarray (n_snapshots, n_sinks), fields X,Y,Z [box, periodic],
UX,UY,UZ [code], M [code], TIME [code]; sinks not yet formed have M = 0).

For every such star and every snapshot after it forms, it saves
  - its mass [Msun]
  - its speed [km/s] relative to the mass-weighted mean velocity of all formed stars at that snapshot
    (speed_kms), and in the box frame (speed_box_kms)
  - the separations [au] to its nearest and 2nd-nearest stars (minimum image), with their sink indices
    and masses
Output: <outdir>/massive_tracks_<stem>_Mge<cut>.pkl, a dict:
  'meta' (units, run, cut, source), 'time_Myr' (since the first star formed, all snapshots),
  'stars': list of dicts, one per star (heaviest final mass first), each with
     sink, m_final, t_form_Myr, snap (row indices), time_Myr, mass, speed_kms, speed_box_kms,
     sep1_au, sep2_au, nb1, nb2, m_nb1, m_nb2   (arrays over the snapshots where the star exists)
Plot with plot_massive_star_tracks.py (small file, can be copied to a laptop).

python3 massive_star_tracks.py raw_stars_full_G400.pkl [--min-mass 3] [--stride 1] [--outdir .]
Memory: the whole pickle is loaded (G400 ~60 GB on disk), then only the needed fields are kept.
Code units as in most_massive_star_companion.py: length 4 pc, velocity 0.18 km/s, time = length/velocity,
mass unit = initial gas mass of the run (from the file name; override with --mass-unit)."""
import argparse, pickle, re, time as _time
from pathlib import Path
import numpy as np
PC, AU, YR = 3.0856775814913673e18, 1.495978707e13, 3.15576e7
MASS_UNIT = {"G50": 1500.0, "G100": 3000.0, "G125": 3750.0, "G150": 4500.0, "G200": 6000.0, "G400": 12000.0}
L_UNIT = 4.0 * PC; V_UNIT = 0.18e5; T_UNIT = L_UNIT / V_UNIT
L_AU = L_UNIT / AU; V_KMS = V_UNIT / 1e5

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pickle", type=Path)
    p.add_argument("--min-mass", type=float, default=3.0, help="final-mass cut in Msun (default 3)")
    p.add_argument("--mass-unit", type=float, default=None)
    p.add_argument("--stride", type=int, default=1, help="use every N-th snapshot (default 1 = all)")
    p.add_argument("--chunk", type=int, default=2000, help="snapshots per block for the distance calculation")
    p.add_argument("--outdir", type=Path, default=Path.cwd())
    a = p.parse_args()
    run = (re.search(r"(G\d+)", a.pickle.stem) or [None, None])[1]
    munit = a.mass_unit or MASS_UNIT[run]
    t0 = _time.time()
    with open(a.pickle, "rb") as f: d = pickle.load(f)
    print(f"Loaded {a.pickle.name}: {d.shape[0]} snapshots x {d.shape[1]} sinks in {_time.time()-t0:.0f} s; mass unit {munit:g} Msun", flush=True)
    d = d[::a.stride] if a.stride > 1 else d
    rows = np.arange(0, d.shape[0] * a.stride, a.stride)[: d.shape[0]]
    # keep only what is needed, as compact float arrays, then drop the recarray
    M = np.asarray(d["M"], dtype=np.float64) * munit
    P = np.stack([np.asarray(d[c], dtype=np.float64) for c in ("X", "Y", "Z")], axis=-1)    # (nt, ns, 3)
    V = np.stack([np.asarray(d[c], dtype=np.float64) for c in ("UX", "UY", "UZ")], axis=-1)
    T = np.asarray(d["TIME"], dtype=np.float64)
    del d
    formed = M > 0
    tsnap = np.where(formed, T, -np.inf).max(axis=1)             # snapshot time [code]
    first = np.argmax(formed.any(axis=1))
    time_Myr = (tsnap - tsnap[first]) * T_UNIT / YR / 1e6
    mfin = M[-1]; sel = np.flatnonzero(mfin > a.min_mass); sel = sel[np.argsort(-mfin[sel])]
    print(f"{formed[-1].sum()} stars at the end; {sel.size} end with M > {a.min_mass:g} Msun: "
          + ", ".join(f"{i} ({mfin[i]:.2f})" for i in sel), flush=True)
    # mass-weighted mean stellar velocity per snapshot (frame for speed_kms)
    msum = M.sum(axis=1, keepdims=True); vcom = (M[..., None] * V).sum(axis=1) / np.where(msum > 0, msum, 1)
    stars = []
    for i in sel:
        live = np.flatnonzero(formed[:, i])
        out = {k: np.full(live.size, np.nan) for k in ("sep1_au", "sep2_au", "m_nb1", "m_nb2")}
        out.update(nb1=np.full(live.size, -1), nb2=np.full(live.size, -1))
        for c0 in range(0, live.size, a.chunk):
            k = live[c0:c0 + a.chunk]
            dr = P[k] - P[k, i][:, None, :]; dr -= np.round(dr)                     # minimum image, unit box
            r = np.sqrt((dr ** 2).sum(-1)); r[~formed[k]] = np.inf; r[:, i] = np.inf
            o = np.argsort(r, axis=1)[:, :2]; ii = np.arange(k.size)
            for q, tag in enumerate(("1", "2")):
                rq = r[ii, o[:, q]]; ok = np.isfinite(rq); s = slice(c0, c0 + k.size)
                out["sep" + tag + "_au"][s] = np.where(ok, rq * L_AU, np.nan)
                out["nb" + tag][s] = np.where(ok, o[:, q], -1)
                out["m_nb" + tag][s] = np.where(ok, M[k, o[:, q]], np.nan)
        stars.append(dict(sink=int(i), m_final=float(mfin[i]), t_form_Myr=float(time_Myr[live[0]]), snap=rows[live],
                          time_Myr=time_Myr[live], mass=M[live, i],
                          speed_kms=np.linalg.norm(V[live, i] - vcom[live], axis=1) * V_KMS,
                          speed_box_kms=np.linalg.norm(V[live, i], axis=1) * V_KMS, **out))
        print(f"  sink {i}: {live.size} snapshots, formed at {time_Myr[live[0]]:.4f} Myr, "
              f"final sep1 {out['sep1_au'][-1]:.0f} au, sep2 {out['sep2_au'][-1]:.0f} au", flush=True)
    meta = dict(source=str(a.pickle), run=run, min_mass_Msun=a.min_mass, mass_unit_Msun=munit, stride=a.stride,
                length_unit_pc=4.0, velocity_unit_kms=V_KMS,
                units=dict(time_Myr="Myr since first star formed", mass="Msun", speed_kms="km/s, relative to the mass-weighted mean stellar velocity",
                           speed_box_kms="km/s, box frame", sep1_au="au, nearest star (minimum image)", sep2_au="au, 2nd-nearest star"))
    a.outdir.mkdir(parents=True, exist_ok=True)
    fn = a.outdir / f"massive_tracks_{a.pickle.stem}_Mge{a.min_mass:g}.pkl"
    with open(fn, "wb") as f: pickle.dump(dict(meta=meta, time_Myr=time_Myr, stars=stars), f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Wrote {fn} ({_time.time()-t0:.0f} s total)")

if __name__ == "__main__":
    main()
