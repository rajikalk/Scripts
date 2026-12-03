#!/usr/bin/env python
"""
Plot the measured accretion rate against the BHL predictions from
BHL_accretion_calculation.py for several measuring-sphere radii and burst events.
Expects the format_version 2 pickles described in BHL_accretion_calculation.py.
"""
import glob
import sys
import argparse
import numpy as np
import pickle
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.ticker import NullFormatter
from matplotlib.lines import Line2D
import os

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "stixsans"  # Force math to use a sans-serif look
    })

ESTIMATORS = ["mean", "median", "mass_weighted"]
ARRAY_KEYS = ["BHL_Acc_acc_low", "BHL_Acc_acc_high", "Bondi_radius", "Rel_speed", "Mach", "Mach_rel"]
LIST_KEYS = ["Density", "Rel_kep"]

#-----------------------------------------------------
parser = argparse.ArgumentParser()
parser.add_argument("-event_id", "--event_identifier", default=2, type=int)
parser.add_argument("-est", "--plot_estimator", default='mass_weighted', choices=ESTIMATORS,
                    help="Which estimator to show")
parser.add_argument('files', nargs='*')
args = parser.parse_args()

#------------------------------------------------------
def load_bhl_pickle(path):
    with open(path, 'rb') as file_open:
        d = pickle.load(file_open)
    if isinstance(d, dict) and d.get("format_version") == 2:
        return d
    print("WARNING: skipping", path, "- old pickle format (BHL arrays were mis-sorted). Rerun BHL_accretion_calculation.py")
    return None

def entry_complete(d, i):
    """True if snapshot i of d has a value for every (N, 3) key (keys added later are missing or all-NaN)."""
    return all(key in d and not np.all(np.isnan(np.asarray(d[key][i], dtype=float))) for key in ARRAY_KEYS)

def merge_bhl_dicts(dicts):
    """Combine dicts snapshot-by-snapshot, unique by File, sorted by Time.
    For a repeated File, a complete entry beats an incomplete one; otherwise later dicts win."""
    entries = {}
    for d in dicts:
        if d is None:
            continue
        for i, fname in enumerate(d["File"]):
            if fname in entries and entry_complete(*entries[fname]) and not entry_complete(d, i):
                continue
            entries[fname] = (d, i)
    if len(entries) == 0:
        return None
    order = sorted(entries, key=lambda f: entries[f][0]["Time"][entries[f][1]])
    merged = {"File": order,
              "Time": np.array([entries[f][0]["Time"][entries[f][1]] for f in order], dtype=float)}
    for key in ARRAY_KEYS:
        # keys missing from older pickles (e.g. Rel_speed) are filled with NaN
        merged[key] = np.array([entries[f][0][key][entries[f][1]] if key in entries[f][0] else [np.nan]*len(ESTIMATORS)
                                for f in order], dtype=float).reshape(-1, len(ESTIMATORS))
    for key in LIST_KEYS:
        merged[key] = [np.asarray(entries[f][0][key][entries[f][1]]) for f in order]
    return merged

def load_bhl_directory(directory):
    """Merged pickle plus any per-rank pickles (e.g. from a run still in progress)."""
    pickle_files = ([directory+'BHL_accretion.pkl'] if os.path.exists(directory+'BHL_accretion.pkl') else []) \
                   + sorted(glob.glob(directory+"BHL_accretion_*.pkl"))
    return merge_bhl_dicts([load_bhl_pickle(p) for p in pickle_files])

#------------------------------------------------------
#Ploting parameters
two_col_width = 7.20472 #inches
single_col_width = 3.50394 #inches
page_height = 10.62472 #inches
font_size = 9

time_bounds = [[3800, 4900],[5575, 5700], [6580, 6720], [7295, 7365], [7850, 7900]]
#time_bounds = [[3800, 4900+500],[5575, 5700+500], [6580, 6720+500], [7295, 7365+500], [7850, 7900+500]]
colours = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red', 'tab:purple', 'tab:brown']
event_IDS = [2, 3, 4, 5]
Radii = [1, 2, 3, 4, 5, 6]
est_ind = ESTIMATORS.index(args.plot_estimator)

# Sink data: the gadi copy, or the local copy when running on the laptop
SINK_PICKLES = ["/g/data/ek9/rlk100/RAMSES/Analysis/Event_plots/particle_data_L20.pkl",
                "/Users/reggie/Documents/Simulation_analysis/FU_ori_analysis/Particle_data_pickles/particle_data_L20.pkl"]
sink_pickle = next((p for p in SINK_PICKLES if os.path.exists(p)), None)
if sink_pickle is None:
    raise SystemExit("ERROR: sink pickle not found, looked for: " + ", ".join(SINK_PICKLES))
print("read pickle", sink_pickle)
with open(sink_pickle, 'rb') as file_open:
    particle_data, counter, sink_id, sink_form_time = pickle.load(file_open)
print("finished reading in pickle")
sys.stdout.flush()


# Load the BHL results once, for both figures
bhl_data = {}
for event_it in event_IDS:
    for rad in Radii:
        directory = "/home/100/rlk100/rlk/RAMSES/Analysis/BHL_analytical_calc/Event_"+str(event_it)+"/Radius_"+str(rad) +"/"
        bhl_data[(event_it, rad)] = load_bhl_directory(directory)
        if bhl_data[(event_it, rad)] is None:
            directory = "/home/100/rlk100/gdata/RAMSES/Analysis/BHL_analytical_calc/Event_"+str(event_it)+"/Radius_"+str(rad) +"/"
            bhl_data[(event_it, rad)] = load_bhl_directory(directory)
            if bhl_data[(event_it, rad)] is None:
                print("No data right now for Event", event_it, "Radius", rad)
            

def get_window(event_it):
    start_time = time_bounds[event_it -1][0]
    end_time = time_bounds[event_it -1][1]
    if event_it == 4 and os.getcwd().split('/')[-1] == 'End_7340':
        end_time = 7340
    start_ind = np.argmin(abs(particle_data['time']-start_time))
    end_ind = np.argmin(abs(particle_data['time']-end_time))
    return start_time, end_time, start_ind, end_ind

def style_panel(ax, event_it, start_time, end_time):
    ax.set_xlabel('Time (yr)', labelpad=-0.2, fontsize=font_size)
    ax.tick_params(axis='x', which='major', direction='in', color='k', top=True)
    ax.tick_params(axis='y', which='major', direction='in', color='k', right=True)
    ax.tick_params(axis='both', labelsize=font_size, labelfontfamily='sans-serif')
    ax.set_xlim([start_time, end_time])
    ax.text(0.05, 0.95, "Event "+str(event_it), transform=ax.transAxes, ha='left', va='top', fontsize=font_size, bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=1))
    pos = ax.get_position()
    ax.set_position([pos.x0, pos.y0, pos.width, pos.height * 0.85])
    if event_it != 2:
        plt.setp(ax.get_yticklabels(), visible=False)
    else:
        # Blank the last x-ticklabel so it doesn't overlap the first label of the next panel
        xticks = [t for t in ax.get_xticks() if start_time <= t <= end_time]
        ax.set_xticks(xticks)
        ax.set_xticklabels(['{:g}'.format(t) for t in xticks[:-1]] + [''])

def add_legend(ax, handles, title):
    ax.legend(handles, [h.get_label() for h in handles],
        loc='upper center',
        bbox_to_anchor=(2.0, -0.25),
        ncol=4,
        title=title,
        title_fontsize=font_size,
    )

estimator_label = args.plot_estimator.replace('_', '-')

#------------------------------------------------------
# Figure 1: measured accretion rate vs BHL prediction
fig, axs = plt.subplots(ncols=4, nrows=1, figsize=(two_col_width, 0.6*single_col_width), sharey=True)
plt.subplots_adjust(hspace=-0.61)
plt.subplots_adjust(wspace=0.0)

for event_it in event_IDS:
    ax = axs.flatten()[event_it-2]
    start_time, end_time, start_ind, end_ind = get_window(event_it)
    handles = []
    lns1 = ax.semilogy(particle_data['time'][start_ind:end_ind], particle_data['mdot'].T[1][start_ind:end_ind], color='k', ls='-', label="Accretion rate")
    handles.append(lns1[0])

    for rad in Radii:
        save_dict = bhl_data[(event_it, rad)]
        if save_dict is None:
            continue
        colour = colours[Radii.index(rad)]
        band = ax.fill_between(save_dict["Time"], save_dict["BHL_Acc_acc_low"][:, est_ind], save_dict["BHL_Acc_acc_high"][:, est_ind],
                               facecolor=to_rgba(colour, 0.15), edgecolor=colour, linewidth=0.5, label="r = "+str(rad)+" au")
        handles.append(band)

    axes_1_twin = ax.twinx()
    lns2 = axes_1_twin.plot(particle_data['time'][start_ind:end_ind], particle_data['separation'][start_ind:end_ind], ls='--', color='k', alpha=0.5, label="Separation")
    handles.append(lns2[0])

    if event_it == 2:
        ax.set_ylabel(r'Accretion rate (M$_\odot$/yr)', labelpad=-0.2, fontsize=font_size)
        ax.set_ylim([5.e-9, 1.e-4])
    if event_it == 5:
        axes_1_twin.set_ylabel('Separation (au)', fontsize=font_size)
    axes_1_twin.set_ylim([5, 70])   # same separation axis in every panel
    axes_1_twin.tick_params(axis='y', labelsize=font_size)
    if event_it != 5:
        plt.setp(axes_1_twin.get_yticklabels(), visible=False)
    style_panel(ax, event_it, start_time, end_time)
    if event_it == 2:
        add_legend(ax, handles, "BHL prediction ("+estimator_label+r", $\alpha$=1–2)")

fig.savefig("BHL_Event_multi_rad_"+args.plot_estimator+".png", format='png', bbox_inches='tight', pad_inches=0.02, dpi=300)
print('Saved figure with BHL Accretion')
sys.stdout.flush()

#------------------------------------------------------
# Figure 2: BHL (Bondi) radius and binary separation (same axis, au), with a reference line at 0.79 au
fig, axs = plt.subplots(ncols=4, nrows=1, figsize=(two_col_width, 0.6*single_col_width), sharey=True)
plt.subplots_adjust(hspace=-0.61)
plt.subplots_adjust(wspace=0.0)

for event_it in event_IDS:
    ax = axs.flatten()[event_it-2]
    start_time, end_time, start_ind, end_ind = get_window(event_it)
    handles = []

    for rad in Radii:
        save_dict = bhl_data[(event_it, rad)]
        if save_dict is None:
            continue
        colour = colours[Radii.index(rad)]
        lns = ax.semilogy(save_dict["Time"], save_dict["Bondi_radius"][:, est_ind], color=colour, ls='-', lw=1, label="r = "+str(rad)+" au")
        handles.append(lns[0])

    lns2 = ax.semilogy(particle_data['time'][start_ind:end_ind], particle_data['separation'][start_ind:end_ind], ls='--', color='k', alpha=0.5, label="Separation")
    handles.append(lns2[0])
    hline = ax.axhline(0.79, ls=':', color='k', alpha=0.7, lw=1, label="0.79 au")
    handles.append(hline)

    if event_it == 2:
        ax.set_ylabel('Radius (au)', labelpad=-0.2, fontsize=font_size)
    style_panel(ax, event_it, start_time, end_time)
    if event_it == 2:
        add_legend(ax, handles, r"Bondi radius, $2GM/(c_s^2+v^2)$ ("+estimator_label+")")

fig.savefig("Bondi_radius_Event_multi_rad_"+args.plot_estimator+".png", format='png', bbox_inches='tight', pad_inches=0.02, dpi=300)
print('Saved figure with Bondi radius')
sys.stdout.flush()

#------------------------------------------------------
# Figure 3: Mach number of the gas in the measuring sphere, with separation.
# Solid: |v_gas - v_sink|/c_s (relative to the sink), dashed: |v_gas|/c_s (simulation frame)
fig, axs = plt.subplots(ncols=4, nrows=1, figsize=(two_col_width, 0.6*single_col_width), sharey=True)
plt.subplots_adjust(hspace=-0.61)
plt.subplots_adjust(wspace=0.0)

for event_it in event_IDS:
    ax = axs.flatten()[event_it-2]
    start_time, end_time, start_ind, end_ind = get_window(event_it)
    handles = []

    for rad in Radii:
        save_dict = bhl_data[(event_it, rad)]
        if save_dict is None:
            continue
        colour = colours[Radii.index(rad)]
        lns = ax.semilogy(save_dict["Time"], save_dict["Mach_rel"][:, est_ind], color=colour, ls='-', lw=1, label="r = "+str(rad)+" au")
        ax.semilogy(save_dict["Time"], save_dict["Mach"][:, est_ind], color=colour, ls='--', lw=0.8, alpha=0.6)
        handles.append(lns[0])

    handles.append(Line2D([], [], color='grey', ls='-', lw=1, label=r"$|v_{\rm gas}-v_{\rm sink}|/c_s$"))
    handles.append(Line2D([], [], color='grey', ls='--', lw=0.8, alpha=0.6, label=r"$|v_{\rm gas}|/c_s$"))

    axes_1_twin = ax.twinx()
    lns2 = axes_1_twin.plot(particle_data['time'][start_ind:end_ind], particle_data['separation'][start_ind:end_ind], ls='--', color='k', alpha=0.5, label="Separation")
    handles.append(lns2[0])

    if event_it == 2:
        ax.set_ylabel('Mach number', labelpad=-0.2, fontsize=font_size)
    ax.yaxis.set_minor_formatter(NullFormatter())   # label decades only
    if event_it == 5:
        axes_1_twin.set_ylabel('Separation (au)', fontsize=font_size)
    axes_1_twin.set_ylim([5, 70])   # same separation axis in every panel
    axes_1_twin.tick_params(axis='y', labelsize=font_size)
    if event_it != 5:
        plt.setp(axes_1_twin.get_yticklabels(), visible=False)
    style_panel(ax, event_it, start_time, end_time)
    if event_it == 2:
        add_legend(ax, handles, "Mach number ("+estimator_label+")")

fig.savefig("Mach_Event_multi_rad_"+args.plot_estimator+".png", format='png', bbox_inches='tight', pad_inches=0.02, dpi=300)
print('Saved figure with Mach number')
sys.stdout.flush()

#------------------------------------------------------
# Figure 4: sound speed (top), Bondi radius (middle) and BHL accretion rate (bottom) for every event.
# The pickles do not store the sound speed, so it is recovered from the Bondi radius, the relative speed
# and the sink mass: R_B = 2GM/(v^2 + c_s^2)  =>  c_s = sqrt(2GM/R_B - v^2). The calculation builds R_B
# from matching estimators of v and c_s, so this gives back the same estimator of c_s.
G_cgs = 6.67408e-8          # cm^3 g^-1 s^-2 (yt's value, as in BHL_accretion_calculation.py)
msun_g = 1.98841586e33      # g
au_cm = 1.495978707e13      # cm
sink_col = list(particle_data['particle_tag']).index(45)   # same sink as particle_data['mdot'].T[1]

def sound_speed_kms(save_dict):
    sink_mass = np.interp(save_dict["Time"], particle_data['time'], particle_data['mass'].T[sink_col])*msun_g
    v2_plus_cs2 = 2*G_cgs*sink_mass/(save_dict["Bondi_radius"][:, est_ind]*au_cm)   # cm^2/s^2
    cs2 = v2_plus_cs2 - (save_dict["Rel_speed"][:, est_ind]*1.e5)**2
    return np.sqrt(np.where(cs2 > 0, cs2, np.nan))/1.e5

fig, axs = plt.subplots(ncols=4, nrows=3, figsize=(two_col_width, 1.6*single_col_width), sharex='col', sharey='row')
plt.subplots_adjust(hspace=0.12, wspace=0.0)   # gap between rows so their top and bottom y labels don't overlap

for event_it in event_IDS:
    col = event_it-2
    ax_cs, ax_rad, ax_acc = axs[0, col], axs[1, col], axs[2, col]
    start_time, end_time, start_ind, end_ind = get_window(event_it)
    handles = []

    for rad in Radii:
        save_dict = bhl_data[(event_it, rad)]
        if save_dict is None:
            continue
        colour = colours[Radii.index(rad)]
        lns = ax_cs.plot(save_dict["Time"], sound_speed_kms(save_dict), color=colour, ls='-', lw=1, label="r = "+str(rad)+" au")
        ax_rad.semilogy(save_dict["Time"], save_dict["Bondi_radius"][:, est_ind], color=colour, ls='-', lw=1)
        ax_acc.fill_between(save_dict["Time"], save_dict["BHL_Acc_acc_low"][:, est_ind], save_dict["BHL_Acc_acc_high"][:, est_ind],
                            facecolor=to_rgba(colour, 0.15), edgecolor=colour, linewidth=0.5)
        handles.append(lns[0])

    # Reference lines: separation and 0.79 au on the radius row, measured accretion rate on the bottom row
    lns_sep = ax_rad.semilogy(particle_data['time'][start_ind:end_ind], particle_data['separation'][start_ind:end_ind], ls='--', color='k', alpha=0.5, label="Separation")
    hline = ax_rad.axhline(0.79, ls=':', color='k', alpha=0.7, lw=1, label="0.79 au")
    lns_acc = ax_acc.semilogy(particle_data['time'][start_ind:end_ind], particle_data['mdot'].T[1][start_ind:end_ind], color='k', ls='-', lw=1, label="Accretion rate")
    handles += [lns_sep[0], hline, lns_acc[0]]

    for row_it, ax in enumerate(axs[:, col]):
        ax.tick_params(axis='x', which='major', direction='in', color='k', top=True)
        ax.tick_params(axis='y', which='both', direction='in', color='k', right=True)
        ax.tick_params(axis='both', labelsize=font_size, labelfontfamily='sans-serif')
        ax.set_xlim([start_time, end_time])
        if row_it == 0:
            ax.text(0.05, 0.95, "Event "+str(event_it), transform=ax.transAxes, ha='left', va='top', fontsize=font_size, bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=1))
        if event_it != 2:
            plt.setp(ax.get_yticklabels(), visible=False)
    ax_acc.set_xlabel('Time (yr)', labelpad=-0.2, fontsize=font_size)
    if event_it == 2:
        ax_cs.set_ylabel(r'$c_s$ (km/s)', labelpad=-0.2, fontsize=font_size)
        ax_rad.set_ylabel('Bondi radius (au)', labelpad=-0.2, fontsize=font_size)
        ax_acc.set_ylabel(r'Accretion rate (M$_\odot$/yr)', labelpad=-0.2, fontsize=font_size)
        ax_acc.set_ylim([5.e-9, 1.e-4])
        # Blank the last x-ticklabel so it doesn't overlap the first label of the next panel
        xticks = [t for t in ax_acc.get_xticks() if start_time <= t <= end_time]
        ax_acc.set_xticks(xticks)
        ax_acc.set_xticklabels(['{:g}'.format(t) for t in xticks[:-1]] + [''])
        legend_handles = handles

axs[2, 0].legend(legend_handles, [h.get_label() for h in legend_handles], loc='upper center', bbox_to_anchor=(2.0, -0.3), ncol=5,
                 title=r"BHL estimates ("+estimator_label+r", $\alpha$=1–2 band)", title_fontsize=font_size, fontsize=font_size)

fig.savefig("BHL_cs_radius_acc_Event_multi_rad_"+args.plot_estimator+".png", format='png', bbox_inches='tight', pad_inches=0.02, dpi=300)
print('Saved figure with sound speed, Bondi radius and BHL accretion')
sys.stdout.flush()
