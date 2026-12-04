#!/usr/bin/env python
"""
Plot, against time, speeds measured relative to the centre of mass (CoM) of sink 45 and its
nearest companion in the Sink 45 Level 20 zoom-in:
  - the bulk gas velocity in a sphere around the CoM, |v_gas,bulk - v_CoM|, from the pickles
    written by binary_com_gas_rel_speed.py (CoM_gas_rel_speed.pkl and/or the per-rank
    CoM_gas_rel_speed_<rank>.pkl, merged here),
  - the speeds of sink 45 and its companion relative to the CoM, |v_sink - v_CoM|, computed from
    the sink pickle written by save_sink_data_parallelised.py (particle_data_45_20.pkl), which
    holds both sinks' masses and velocities for every sink snapshot,
  - or, in the second set of figures, the speed of the two sinks relative to each other,
    |v_companion - v_sink|, in place of their speeds relative to the CoM.

The gas is drawn as its mass-weighted mean (solid), mean (dotted) and median (dash-dot), with a
shaded band spanning the three.

Figures:
  CoM_rel_speed_events.pdf    : one panel per burst event, separation on a twin axis
  CoM_rel_speed_all.pdf       : the whole run
  Binary_rel_speed_events.pdf : as above, with the sinks' mutual speed instead of their CoM-relative speeds
  Binary_rel_speed_all.pdf

Example:
  python plot_binary_com_rel_speed.py -gas_dir /path/to/CoM_gas_rel_speed/pickles/ -sink_pickle /path/to/particle_data_45_20.pkl
"""
import glob
import os
import sys
import argparse
import pickle
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "stixsans"  # Force math to use a sans-serif look
    })

ESTIMATORS = ["mean", "median", "mass_weighted"]
GAS_SAVE_NAME = "CoM_gas_rel_speed"
SINK_PICKLE_DEFAULTS = ["./particle_data_45_20.pkl",
                        "/home/100/rlk100/gdata/RAMSES/Analysis/Sink_pickles/Resolution_study/particle_data_45_20.pkl"]

parser = argparse.ArgumentParser()
parser.add_argument("-gas_dir", "--gas_pickle_directory", default='./', type=str,
                    help="Directory holding the pickles from binary_com_gas_rel_speed.py")
parser.add_argument("-sink_pickle", "--sink_pickle", default=None, type=str,
                    help="Sink pickle from save_sink_data_parallelised.py (default: first of " + ", ".join(SINK_PICKLE_DEFAULTS) + " that exists)")
parser.add_argument('files', nargs='*')
args = parser.parse_args()

#------------------------------------------------------
SINK_ID = 45
SPEED_YMIN = 0.04   # lower limit of the speed axis [km/s]

#------------------------------------------------------
# Gas pickles from binary_com_gas_rel_speed.py
def load_gas_pickles(directory):
    """Merge CoM_gas_rel_speed.pkl and the per-rank pickles: unique by File (later wins), sorted by Time."""
    directory = os.path.join(directory, '')
    paths = ([directory+GAS_SAVE_NAME+'.pkl'] if os.path.exists(directory+GAS_SAVE_NAME+'.pkl') else []) \
            + sorted(glob.glob(directory+GAS_SAVE_NAME+"_*.pkl"))
    entries = {}
    radii = set()
    for path in paths:
        with open(path, 'rb') as file_open:
            d = pickle.load(file_open)
        radii.add(d["Measuring_radius_au"])
        for i, fname in enumerate(d["File"]):
            entries[fname] = (d, i)
    if len(radii) > 1:
        raise SystemExit("ERROR: gas pickles in " + directory + " were made with different sphere radii " + str(sorted(radii)))
    print("Read", len(paths), "gas pickle(s) from", directory, "with", len(entries), "outputs")
    if len(entries) == 0:
        return None
    order = sorted(entries, key=lambda f: entries[f][0]["Time"][entries[f][1]])
    return {"Measuring_radius_au": radii.pop(),
            "File": order,
            "Time": np.array([entries[f][0]["Time"][entries[f][1]] for f in order], dtype=float),
            "Rel_speed": np.array([entries[f][0]["Rel_speed"][entries[f][1]] for f in order], dtype=float).reshape(-1, len(ESTIMATORS)),
            "Companion_id": np.array([entries[f][0]["Companion_id"][entries[f][1]] for f in order], dtype=int)}

#------------------------------------------------------
# Sink pickle from save_sink_data_parallelised.py
def load_sink_data(path):
    """CoM-relative speeds of sink 45 and its nearest sink, for every snapshot in the sink pickle."""
    if path is None:
        path = next((p for p in SINK_PICKLE_DEFAULTS if os.path.exists(p)), None)
    if path is None or not os.path.exists(path):
        print("WARNING: no sink pickle found (looked for", path if path else " and ".join(SINK_PICKLE_DEFAULTS) + ")")
        print("         Plotting gas only. Make it with save_sink_data_parallelised.py, or pass -sink_pickle")
        return None
    with open(path, 'rb') as file_open:
        particle_data, counter, sink_ind, sink_form_time = pickle.load(file_open)
    if 'closest_velocity' not in particle_data:
        raise SystemExit("ERROR: " + path + " has no sink velocities - rerun the updated save_sink_data_parallelised.py to rebuild it")
    if int(sink_ind) != SINK_ID:
        print("WARNING:", path, "is for sink", sink_ind, "not sink", SINK_ID)
    keys = ['time', 'mass', 'closest_mass', 'velocity', 'closest_velocity', 'separation', 'closest_sink']
    n = min(len(particle_data[key]) for key in keys)   # guard against a pickle saved mid-update
    time = np.asarray(particle_data['time'], dtype=float)[:n]
    mass = np.asarray(particle_data['mass'], dtype=float)[:n, None]
    closest_mass = np.asarray(particle_data['closest_mass'], dtype=float)[:n, None]
    vel = np.asarray(particle_data['velocity'], dtype=float)[:n]                   # km/s
    closest_vel = np.asarray(particle_data['closest_velocity'], dtype=float)[:n]   # km/s
    com_vel = (vel*mass + closest_vel*closest_mass)/(mass + closest_mass)
    order = np.argsort(time, kind='stable')
    print("Read", path, "with", n, "sink snapshots")
    return {"Time": time[order],
            "Sink_rel_speed": np.sqrt(np.sum((vel - com_vel)**2, axis=1))[order],
            "Companion_rel_speed": np.sqrt(np.sum((closest_vel - com_vel)**2, axis=1))[order],
            "Mutual_speed": np.sqrt(np.sum((closest_vel - vel)**2, axis=1))[order],   # |v_companion - v_sink|
            "CoM_speed": np.sqrt(np.sum(com_vel**2, axis=1))[order],   # |v_CoM| in the simulation frame
            "Separation": np.asarray(particle_data['separation'], dtype=float)[:n][order],
            "Companion_id": np.asarray(particle_data['closest_sink'], dtype=float)[:n][order].astype(int)}

#------------------------------------------------------
gas_data = load_gas_pickles(args.gas_pickle_directory)
sink_data = load_sink_data(args.sink_pickle)
if gas_data is None and sink_data is None:
    raise SystemExit("ERROR: no gas pickles and no sink data found - nothing to plot")
if sink_data is not None:
    companions, first_inds = np.unique(sink_data["Companion_id"], return_index=True)
    print("Nearest sink(s) to sink", SINK_ID, "in the sink data:", companions[np.argsort(first_inds)])

#------------------------------------------------------
#Ploting parameters
two_col_width = 7.20472 #inches
single_col_width = 3.50394 #inches
page_height = 10.62472 #inches
font_size = 9

time_bounds = [[3800, 4900],[5575, 5700], [6580, 6720], [7295, 7365], [7850, 7900]]
event_IDS = [2, 3, 4, 5]
burst_bounds_true = [[], [5675, 5700], [6655, 6720], [7325, 7365], [7860, 7900]]   # as in the *_frames.py scripts

def highlight_burst(ax, event_it):
    """Orange shading as in the suppression, burst and post-burst frames: the observed window
    (burst start -15 to +90 yr) at low alpha, and the burst itself (start to +20 yr) drawn on top so it is darker."""
    burst_start = burst_bounds_true[event_it-1][0]
    ax.axvspan(burst_start - 15, burst_start + 90, color='orange', alpha=0.2, linewidth=0)
    ax.axvspan(burst_start, burst_start + 20, color='orange', alpha=0.2, linewidth=0)
GAS_LINES = [("mass_weighted", "mass-weighted", '-'), ("mean", "mean", ':'), ("median", "median", '-.')]   # (estimator, label, linestyle)
sink_colour, companion_colour, gas_colour, mutual_colour = 'b', 'orange', 'k', 'tab:purple'
# mode "com": sinks' speeds relative to the CoM; mode "mutual": the sinks' speed relative to each other
LEGEND_TITLES = {"com": r"Speed relative to the binary CoM, $|v - v_{\rm CoM}|$",
                 "mutual": r"Gas speed relative to the binary CoM, $|v_{\rm gas} - v_{\rm CoM}|$"}

def plot_speeds(ax, t_min, t_max, mode):
    """Draw every speed inside [t_min, t_max] on ax, plus separation on a twin axis. Returns (handles, twin)."""
    handles = []
    if gas_data is not None:
        win = (gas_data["Time"] >= t_min) & (gas_data["Time"] <= t_max)
        ax.fill_between(gas_data["Time"][win], np.min(gas_data["Rel_speed"][win], axis=1), np.max(gas_data["Rel_speed"][win], axis=1),
                        color=gas_colour, alpha=0.15, linewidth=0)
        radius_label = str(int(round(gas_data["Measuring_radius_au"])))
        for est, est_label, ls in GAS_LINES:
            ln = ax.semilogy(gas_data["Time"][win], gas_data["Rel_speed"][win, ESTIMATORS.index(est)], color=gas_colour, ls=ls, lw=1,
                             label="Gas bulk ("+radius_label+" au, "+est_label+")")
            handles.append(ln[0])
    twin = None
    if sink_data is not None:
        win = (sink_data["Time"] >= t_min) & (sink_data["Time"] <= t_max)
        if mode == "com":
            ln = ax.semilogy(sink_data["Time"][win], sink_data["Sink_rel_speed"][win], color=sink_colour, lw=2, label="Candidate 3")
            handles.append(ln[0])
            ln = ax.semilogy(sink_data["Time"][win], sink_data["Companion_rel_speed"][win], color=companion_colour, ls=":", lw=2, label="Nearest star")
            handles.append(ln[0])
        else:
            ln = ax.semilogy(sink_data["Time"][win], sink_data["Mutual_speed"][win], color=mutual_colour, lw=2,
                             label=r"Candidate 3 vs nearest star, $|v_{\rm star} - v_{\rm cand}|$")
            handles.append(ln[0])
        # Mark the times the nearest sink changes
        changes = np.where(np.diff(sink_data["Companion_id"]) != 0)[0] + 1
        changes = changes[(sink_data["Time"][changes] >= t_min) & (sink_data["Time"][changes] <= t_max)]
        for ind in changes:
            ax.axvline(sink_data["Time"][ind], color='r', ls=':', lw=0.8)
        if len(changes) > 0:
            handles.append(Line2D([], [], color='r', ls=':', lw=0.8, label="Companion changes"))
        twin = ax.twinx()
        ln = twin.plot(sink_data["Time"][win], sink_data["Separation"][win], ls='--', color='k', alpha=0.5, label="Separation")
        handles.append(ln[0])
        twin.tick_params(axis='y', labelsize=font_size, direction='in')
    return handles, twin

def style_axes(ax, t_min, t_max):
    ax.set_xlabel('Time (yr)', labelpad=-1, fontsize=font_size)   # tucked up against the tick labels, to leave room for the legend
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.tick_params(axis='x', which='both', direction='in', color='k', top=True)
    ax.tick_params(axis='y', which='both', direction='in', color='k', right=True)
    ax.tick_params(axis='both', labelsize=font_size, labelfontfamily='sans-serif')
    ax.set_xlim([t_min, t_max])

def add_legend(ax, handles, x_anchor, mode):
    # Put the legend's top exactly at the bottom of the 'Time (yr)' label, measured from the drawn figure
    fig = ax.figure
    fig.canvas.draw()
    label_box = ax.xaxis.label.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transAxes.inverted())
    ax.legend(handles, [h.get_label() for h in handles], loc='upper center', bbox_to_anchor=(x_anchor, label_box.y0),
              ncol=min(len(handles), 3), fontsize=font_size, borderpad=0.1, borderaxespad=0,
              title=LEGEND_TITLES[mode], title_fontsize=font_size)

def shared_ylim(axes_list, values):
    values = np.concatenate([np.ravel(v) for v in values]) if len(values) > 0 else np.array([])
    values = values[np.isfinite(values) & (values > 0)]
    if len(values) > 0:
        for ax in axes_list:
            ax.set_ylim([SPEED_YMIN, max(1.25*np.max(values), 2*SPEED_YMIN)])

def values_in(t_min, t_max, mode):
    vals = []
    if gas_data is not None:
        vals.append(gas_data["Rel_speed"][(gas_data["Time"] >= t_min) & (gas_data["Time"] <= t_max)])
    if sink_data is not None:
        win = (sink_data["Time"] >= t_min) & (sink_data["Time"] <= t_max)
        if mode == "com":
            vals += [sink_data["Sink_rel_speed"][win], sink_data["Companion_rel_speed"][win]]
        else:
            vals.append(sink_data["Mutual_speed"][win])
    return vals

#------------------------------------------------------
def make_figures(mode, prefix):
    # Figure 1: one panel per burst event
    fig, axs = plt.subplots(ncols=len(event_IDS), nrows=1, figsize=(two_col_width, 0.45*single_col_width), sharey=True)
    plt.subplots_adjust(wspace=0.0)
    all_vals, twins = [], []
    for event_it in event_IDS:
        ax = axs.flatten()[event_IDS.index(event_it)]
        start_time, end_time = time_bounds[event_it-1]
        handles, twin = plot_speeds(ax, start_time, end_time, mode)
        all_vals += values_in(start_time, end_time, mode)
        style_axes(ax, start_time, end_time)
        ax.text(0.05, 0.95, "Event "+str(event_it), transform=ax.transAxes, ha='left', va='top', fontsize=font_size,
                bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=1))
        pos = ax.get_position()
        ax.set_position([pos.x0, pos.y0, pos.width, pos.height * 0.85])
        if event_it == event_IDS[0]:
            ax.set_ylabel('Speed (km/s)', labelpad=-0.2, fontsize=font_size)
            # Blank the last x-ticklabel so it doesn't overlap the first label of the next panel
            xticks = [t for t in ax.get_xticks() if start_time <= t <= end_time]
            ax.set_xticks(xticks)
            ax.set_xticklabels(['{:g}'.format(t) for t in xticks[:-1]] + [''])
            legend_handles = handles
        if twin is not None:
            twins.append(twin)
            if event_it != event_IDS[-1]:
                plt.setp(twin.get_yticklabels(), visible=False)
            else:
                twin.set_ylabel('Separation (au)', fontsize=font_size)
    shared_ylim(axs.flatten(), all_vals)
    if len(twins) > 0:
        sep_vals = np.concatenate([sink_data["Separation"][(sink_data["Time"] >= time_bounds[e-1][0]) & (sink_data["Time"] <= time_bounds[e-1][1])]
                                   for e in event_IDS])
        if len(sep_vals) > 0:
            for twin in twins:
                twin.set_ylim([0.8*np.min(sep_vals), 1.1*np.max(sep_vals)])   # same separation axis in every panel
    add_legend(axs.flatten()[0], legend_handles, len(event_IDS)/2, mode)
    fig.savefig(prefix+"_events.pdf", format='pdf', bbox_inches='tight', pad_inches=0.02)
    print("Saved "+prefix+"_events.pdf")
    sys.stdout.flush()

    # Figure 2: the whole run
    t_all = np.concatenate(([] if gas_data is None else [gas_data["Time"]]) + ([] if sink_data is None else [sink_data["Time"]]))
    t_min, t_max = np.min(t_all), np.max(t_all)
    fig, ax = plt.subplots(figsize=(two_col_width, 0.45*single_col_width))
    handles, twin = plot_speeds(ax, t_min, t_max, mode)
    style_axes(ax, t_min, t_max)
    ax.set_ylabel('Speed (km/s)', labelpad=-0.2, fontsize=font_size)
    shared_ylim([ax], values_in(t_min, t_max, mode))
    for event_it in event_IDS:
        highlight_burst(ax, event_it)
    if twin is not None:
        twin.set_ylabel('Separation (au)', fontsize=font_size)
        twin.set_yscale('log')
    add_legend(ax, handles, 0.5, mode)
    fig.savefig(prefix+"_all.pdf", format='pdf', bbox_inches='tight', pad_inches=0.02)
    print("Saved "+prefix+"_all.pdf")
    sys.stdout.flush()
    plt.close('all')

make_figures("com", "CoM_rel_speed")
if sink_data is not None:
    make_figures("mutual", "Binary_rel_speed")
