#!/usr/bin/env python3
"""
3D velocity dispersion of sink particles vs time, for the raw_stars_full_G*.pkl pickles.

Variant of velocity_dispersion_3d.py with the >=3 Msun bin split into 3-10 and >10 Msun
(MASS_BINS_MSUN below, or --mass_bins). Everything else is unchanged.

Each pickle holds one numpy record array of shape (n_steps, n_sinks) with fields
x y z ux uy uz px py pz m dm il u rho t texplode version time tflush r mu owner.
A sink that has not formed yet has m = 0 (and time = 0) in that row.

The arrays are memory-mapped straight from the pickle and read in chunks of time steps, so a
multi-GB file never has to fit in memory. (The array's dtype, shape and byte offset are read from
the pickle header; if that ever fails the script falls back to a normal pickle.load.)

At every time step, over the stars (sinks) that have formed (m > 0), with velocities in km/s,
the pickle stores for each run:
    Time        simulation time (code units)
    Time_Myr    time since the first star formed in that run (Myr)
    massbin_*   the same per stellar-mass bin (MASS_BINS_MSUN, mass at that step): massbin_edges_Msun,
                massbin_N_stars, massbin_sigma_x2/y2/z2 and massbin_sigma_3d, each of shape (n_steps, n_bins)
    N_stars     number of formed stars
    sigma_x2, sigma_y2, sigma_z2   variance of each velocity component (population, ddof=0), (km/s)^2
    sigma_3d    sqrt(sigma_x2 + sigma_y2 + sigma_z2), the 3D velocity dispersion (km/s)
    M_stars_Msun  total mass in formed stars (Msun)
    SFE         star formation efficiency, M_stars_Msun / M_gas_initial_Msun
                (M_gas_initial_Msun defaults to the run's code mass unit, i.e. the total gas mass in the
                 4 pc box at mean density 1 in code units; override with --gas_mass)
Steps with fewer than 2 formed stars get NaN for the dispersions.

Output: one pickle (default velocity_dispersions.pkl) holding
    {'units': {...}, 'runs': {'G50': {...arrays...}, 'G100_256': {...}, ...}}
It is rewritten after each run, so a crash keeps the runs already done.

Usage
    python velocity_dispersion_3d_10Msun.py --data_dir /path/to/Raw_sink_pickles
    python velocity_dispersion_3d.py --data_dir ... --runs raw_stars_full_G50.pkl raw_stars_full_G400.pkl
    python velocity_dispersion_3d.py --plot velocity_dispersions.pkl          # replot only
"""
import argparse, io, os, pickle, pickletools, sys, time as _time
import warnings
import numpy as np

PICKLES = ['raw_stars_full_G50.pkl', 'raw_stars_full_G100_256.pkl', 'raw_stars_full_G125.pkl',
           'raw_stars_full_G150.pkl', 'raw_stars_full_G200.pkl', 'raw_stars_full_G400.pkl']
VELOCITY_UNIT_KMS = 0.18                     # code velocity unit (0.18 km/s), same for every run
TIME_UNIT_S = 685706129102738.9              # code time unit
MYR_S = 3.15576e13
TIME_UNIT_MYR = TIME_UNIT_S / MYR_S
MASS_UNIT_MSUN = {'50': 1500, '100': 3000, '125': 3750, '150': 4500, '200': 6000, '400': 12000}
# Stellar mass bins (Msun) for the per-bin dispersions; each star is binned by its mass at that step.
MASS_BINS_MSUN = [0, 0.1, 0.3, 1.0, 3.0, 10.0, np.inf]
# Initial gas mass used for the SFE. Default: the code mass unit, which is the total gas mass in the box
# when the initial mean density is 1 in code units (density_unit = mass_unit / (4 pc)^3).
INITIAL_GAS_MASS_MSUN = dict(MASS_UNIT_MSUN)


def label_of(fname):
    """'raw_stars_full_G100_256.pkl' -> 'G100_256'."""
    return os.path.basename(fname).replace('raw_stars_full_', '').replace('.pkl', '')


def density_id(label):
    """'G100_256' -> '100'."""
    return label[1:].split('_')[0]


# ---------------------------------------------------------------- reading the pickle header
_OPS = {o.code.encode('latin1'): o for o in pickletools.opcodes}
_LEN_BYTES = {'bytes1': 1, 'string1': 1, 'unicodestring1': 1, 'bytes4': 4, 'string4': 4,
              'unicodestring4': 4, 'bytes8': 8, 'unicodestring8': 8, 'bytearray8': 8}


class _ArrayStub:
    """Stands in for numpy's array reconstructor so the header can be unpickled without the data."""
    def __init__(self, *args):
        self.args = args

    def __setstate__(self, state):
        self.state = state


class _HeaderUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if name == '_reconstruct':
            return _ArrayStub
        return super().find_class(module, name)


def open_record_array(fname):
    """Memory-map the (n_steps, n_sinks) record array stored in fname."""
    f = open(fname, 'rb')
    pos, blob = 0, None
    while True:                                   # walk the opcodes, skipping over big payloads
        f.seek(pos)
        c = f.read(1)
        if not c:
            raise ValueError('reached end of file without STOP')
        op = _OPS[c]
        start, pos, arg = pos, pos + 1, op.arg
        if op.name == 'STOP':
            break
        if arg is None:
            continue
        if arg.n > 0:
            pos += arg.n
            continue
        if arg.name.startswith('stringnl') or arg.name in ('decimalnl_short', 'decimalnl_long', 'floatnl'):
            for _ in range(2 if arg.name == 'stringnl_noescape_pair' else 1):
                f.seek(pos)
                pos += len(f.readline())
            continue
        lw = _LEN_BYTES[arg.name]
        f.seek(pos)
        length = int.from_bytes(f.read(lw), 'little')
        pos += lw
        if op.name in ('BINBYTES', 'BINBYTES8', 'BYTEARRAY8') and length > 1_000_000:
            if blob is not None:
                raise ValueError('more than one large array in the pickle')
            blob = (start, op, lw, pos, length)
        pos += length
    if blob is None:
        raise ValueError('no large array found in the pickle')
    start, op, lw, data_off, length = blob
    f.seek(0)
    head = f.read(start)
    f.seek(data_off + length)
    tail = f.read()
    f.close()
    patched = head + op.code.encode('latin1') + (0).to_bytes(lw, 'little') + tail
    obj = _HeaderUnpickler(io.BytesIO(patched)).load()
    _, shape, dtype, fortran, _ = obj.state
    if int(np.prod(shape)) * dtype.itemsize != length:
        raise ValueError('header shape/dtype does not match the data size')
    return np.memmap(fname, dtype=dtype, mode='r', offset=data_off, shape=tuple(shape),
                     order='F' if fortran else 'C')


def load_record_array(fname):
    try:
        return open_record_array(fname), 'memmap'
    except Exception as err:                      # fall back to a plain load (needs the RAM)
        print(f'  header read failed ({err!r}); falling back to pickle.load', flush=True)
        with open(fname, 'rb') as f:
            return pickle.load(f), 'pickle.load'


# ---------------------------------------------------------------- the calculation
def dispersions(fname, target_chunk_bytes=2e8, mass_unit_msun=None):
    arr, how = load_record_array(fname)
    n_steps, n_sinks = arr.shape
    chunk = max(1, int(target_chunk_bytes // (n_sinks * arr.dtype.itemsize)))
    print(f'  {n_steps} steps x {n_sinks} sinks ({how}), {chunk} steps per chunk', flush=True)
    out = {k: np.full(n_steps, np.nan) for k in
           ('time_code', 'sigma_x', 'sigma_y', 'sigma_z', 'sigma_3d', 'std_speed', 'mean_speed',
            'mean_vx', 'mean_vy', 'mean_vz', 'sink_mass_code')}
    out['n_sinks'] = np.zeros(n_steps, dtype=np.int64)
    nbins = len(MASS_BINS_MSUN) - 1
    bn = np.zeros((n_steps, nbins), dtype=np.int64)
    bvar = np.full((n_steps, nbins, 3), np.nan)
    t0 = _time.time()
    for i0 in range(0, n_steps, chunk):
        i1 = min(n_steps, i0 + chunk)
        block = np.asarray(arr[i0:i1])
        m = block['m'].astype(float)
        formed = m > 0
        n = formed.sum(axis=1)
        v = [np.where(formed, block[k].astype(float) * VELOCITY_UNIT_KMS, np.nan) for k in ('ux', 'uy', 'uz')]
        with np.errstate(invalid='ignore', divide='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                sig = [np.nanstd(c, axis=1) for c in v]
                mean = [np.nanmean(c, axis=1) for c in v]
                speed = np.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
                out['std_speed'][i0:i1] = np.nanstd(speed, axis=1)
                out['mean_speed'][i0:i1] = np.nanmean(speed, axis=1)
        for k, s, mu in zip('xyz', sig, mean):
            out[f'sigma_{k}'][i0:i1] = s
            out[f'mean_v{k}'][i0:i1] = mu
        out['sigma_3d'][i0:i1] = np.sqrt(sig[0] ** 2 + sig[1] ** 2 + sig[2] ** 2)
        out['n_sinks'][i0:i1] = n
        if mass_unit_msun is not None:                   # per-mass-bin variances
            m_msun = m * mass_unit_msun
            for j in range(len(MASS_BINS_MSUN) - 1):
                inb = formed & (m_msun >= MASS_BINS_MSUN[j]) & (m_msun < MASS_BINS_MSUN[j + 1])
                bn[i0:i1, j] = inb.sum(axis=1)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', RuntimeWarning)
                    for a, c in enumerate(v):
                        bvar[i0:i1, j, a] = np.nanvar(np.where(inb, c, np.nan), axis=1)
        out['sink_mass_code'][i0:i1] = m.sum(axis=1)
        out['time_code'][i0:i1] = block['time'].astype(float).max(axis=1)   # time is 0 for unformed sinks
        if (i0 // chunk) % 50 == 0:
            print(f'    {i1}/{n_steps} steps ({_time.time() - t0:.0f} s)', flush=True)
    few = out['n_sinks'] < 2
    for k in ('sigma_x', 'sigma_y', 'sigma_z', 'sigma_3d', 'std_speed'):
        out[k][few] = np.nan
    return {'Time': out['time_code'],
            'Time_Myr': (out['time_code'] - out['time_code'][0]) * TIME_UNIT_MYR,   # since the first star formed
            'N_stars': out['n_sinks'],
            'sigma_x2': out['sigma_x'] ** 2,
            'sigma_y2': out['sigma_y'] ** 2,
            'sigma_z2': out['sigma_z'] ** 2,
            'sigma_3d': np.sqrt(out['sigma_x'] ** 2 + out['sigma_y'] ** 2 + out['sigma_z'] ** 2),
            'M_stars_code': out['sink_mass_code'],
            **({} if mass_unit_msun is None else _massbin_result(bn, bvar))}


def _massbin_result(bn, bvar):
    bvar = bvar.copy()
    bvar[bn < 2] = np.nan                                # a dispersion needs at least 2 stars
    return {'massbin_edges_Msun': np.array(MASS_BINS_MSUN),
            'massbin_N_stars': bn,                        # (n_steps, n_bins)
            'massbin_sigma_x2': bvar[..., 0], 'massbin_sigma_y2': bvar[..., 1], 'massbin_sigma_z2': bvar[..., 2],
            'massbin_sigma_3d': np.sqrt(bvar.sum(axis=2))}


# ---------------------------------------------------------------- plotting
def running_mean(y, t, window_myr=0.01):
    w = max(1, int(round(window_myr / np.median(np.diff(t)))))
    ok = np.isfinite(y)
    k = np.ones(w)
    s = np.convolve(np.where(ok, y, 0), k, 'same')
    c = np.convolve(ok.astype(float), k, 'same')
    r = s / np.where(c > 0, c, np.nan)
    r[c < w / 2] = np.nan
    return r


def plot(pkl, quantity='sigma_3d', out=None, window_myr=0.01):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(pkl, 'rb') as f:
        d = pickle.load(f)
    runs = sorted(d['runs'], key=lambda s: int(density_id(s)))
    colors = [plt.cm.viridis(x) for x in np.linspace(0.0, 0.85, max(len(runs), 2))]
    ylabels = {'sigma_3d': r'3D velocity dispersion $\sigma_{\rm 3D}$ (km s$^{-1}$)',
               'sigma_x2': r'$\sigma_x^2$ (km$^2$ s$^{-2}$)', 'sigma_y2': r'$\sigma_y^2$ (km$^2$ s$^{-2}$)',
               'sigma_z2': r'$\sigma_z^2$ (km$^2$ s$^{-2}$)',
               'SFE': r'Star formation efficiency $M_\star / M_{\rm gas,0}$', 'M_stars_Msun': r'$M_\star$ (M$_\odot$)'}
    fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=200)
    tmax = 0
    for run, col in zip(runs, colors):
        r = d['runs'][run]
        t, y = r['Time_Myr'], r[quantity]
        tmax = max(tmax, t[-1])
        ax.plot(t, running_mean(y, t, window_myr), color=col, lw=1.4,
                label=f'{run}  (N$_{{\\rm end}}$ = {r["N_stars"][-1]})')
    ax.set_xlabel('Time since first sink formation (Myr)')
    ax.set_ylabel(ylabels.get(quantity, quantity))
    ax.set_xlim(0, tmax)
    ax.set_ylim(0, None)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.grid(axis='y', color='#e6e5e1', lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1.0),
              title=f'Run ({window_myr:g} Myr running mean)', title_fontsize=8, alignment='left')
    fig.tight_layout()
    out = out or f'{quantity}_vs_time.png'
    fig.savefig(out)
    print('saved', out)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data_dir', default='.', help='folder holding the raw_stars_full_G*.pkl files')
    ap.add_argument('--runs', nargs='+', default=PICKLES, help='pickle file names to process')
    ap.add_argument('--out', default='velocity_dispersions_10Msun.pkl', help='output pickle')
    ap.add_argument('--mass_bins', nargs='+', type=float, default=None, metavar='MSUN',
                    help='stellar mass bin edges in Msun (default: %s); use inf for no upper limit' % MASS_BINS_MSUN)
    ap.add_argument('--chunk_mb', type=float, default=200, help='approximate memory per chunk (MB)')
    ap.add_argument('--gas_mass', nargs='+', default=[], metavar='LABEL=MSUN',
                    help='initial gas mass for the SFE, e.g. G50=1500 G100_256=3000 (default: the code mass unit)')
    ap.add_argument('--plot', metavar='PKL', help='only plot an existing output pickle')
    ap.add_argument('--quantity', default='sigma_3d', help='what --plot draws: sigma_3d, sigma_x2, sigma_y2, sigma_z2, SFE or M_stars_Msun')
    args = ap.parse_args()

    if args.plot:
        plot(args.plot, args.quantity)
        return
    if args.mass_bins:
        MASS_BINS_MSUN[:] = args.mass_bins
    gas_override = {k: float(v) for k, v in (a.split('=') for a in args.gas_mass)}

    result = {'units': {'Time': f'code units ({TIME_UNIT_S} s each)',
                        'Time_Myr': 'Myr since the first star formed in that run',
                        'N_stars': 'number of formed stars (sinks with m > 0)',
                        'sigma_x2, sigma_y2, sigma_z2': '(km/s)^2, variance (ddof=0) of v_x, v_y, v_z over formed stars',
                        'sigma_3d': 'km/s, sqrt(sigma_x2 + sigma_y2 + sigma_z2)',
                        'M_stars_Msun': 'Msun, total mass of formed stars',
                        'M_gas_initial_Msun': 'Msun, initial gas mass used for the SFE (default: code mass unit)',
                        'SFE': 'M_stars_Msun / M_gas_initial_Msun',
                        'massbin_*': 'per stellar-mass bin (edges massbin_edges_Msun, by mass at each step); arrays (n_steps, n_bins)',
                        'velocity_code_unit': '0.18 km/s'},
              'runs': {}}
    if os.path.exists(args.out):                  # keep runs from an earlier partial job
        with open(args.out, 'rb') as f:
            old = pickle.load(f)
        result['runs'].update(old.get('runs', {}))
        print(f'loaded {len(result["runs"])} earlier run(s) from {args.out}; they will be redone if listed')

    for name in args.runs:
        fname = os.path.join(args.data_dir, name)
        label = label_of(name)
        if not os.path.exists(fname):
            print(f'{label}: {fname} not found, skipping', flush=True)
            continue
        print(f'{label}: reading {fname}', flush=True)
        t0 = _time.time()
        r = dispersions(fname, args.chunk_mb * 1e6, MASS_UNIT_MSUN[density_id(label)])
        mu = MASS_UNIT_MSUN[density_id(label)]
        m_gas = gas_override.get(label, INITIAL_GAS_MASS_MSUN[density_id(label)])
        r['mass_unit_Msun'] = mu
        r['M_stars_Msun'] = r.pop('M_stars_code') * mu
        r['M_gas_initial_Msun'] = m_gas
        r['SFE'] = r['M_stars_Msun'] / m_gas
        r['source_file'] = os.path.abspath(fname)
        result['runs'][label] = r
        with open(args.out + '.tmp', 'wb') as f:
            pickle.dump(result, f, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(args.out + '.tmp', args.out)
        late = r['Time_Myr'] > 0.5 * r['Time_Myr'][-1]
        print(f'{label}: done in {_time.time() - t0:.0f} s; {len(r["Time"])} steps, {r["N_stars"][-1]} stars at end, '
              f'{r["Time_Myr"][-1]:.3f} Myr; sigma_3d at end {r["sigma_3d"][-1]:.3f} km/s, '
              f'median over 2nd half {np.nanmedian(r["sigma_3d"][late]):.3f} km/s; '
              f'M_stars at end {r["M_stars_Msun"][-1]:.2f} Msun, SFE at end {r["SFE"][-1]:.4f}', flush=True)
    print('wrote', args.out)


if __name__ == '__main__':
    main()
