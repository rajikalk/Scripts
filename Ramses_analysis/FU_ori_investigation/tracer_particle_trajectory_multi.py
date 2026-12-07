#!/usr/bin/env python
#In this script we are trying to learn how mass is primarily being accreted
import pickle
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl

mpl.rcParams['mathtext.fontset'] = 'stixsans'
mpl.rcParams['mathtext.it'] = 'Arial:italic'
mpl.rcParams['mathtext.rm'] = 'Arial'
mpl.rcParams['mathtext.bf'] = 'Arial:bold'
mpl.rcParams['mathtext.sf'] = 'Arial'
mpl.rcParams['mathtext.default'] = 'regular'
mpl.rcParams['font.sans-serif'] = 'Arial'
mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['text.latex.preamble'] = r"\usepackage{siunitx}" r"\sisetup{detect-all}" r"\usepackage{helvet}" r"\usepackage{sansmath}" r"\sansmath"               # <- tricky! -- gotta actually tell tex to use!

two_col_width = 7.20472 #inches
single_col_width = 3.50394 #inches
page_height = 10.62472 #inches
font_size = 9
mutation_scale = 5
linewidth = 0.8
axis_lim = 15        # top row: x in [-axis_lim, axis_lim], y in [-1, axis_lim] (au)
zoom_axis_lim = 5    # bottom row: x in [-zoom_axis_lim, zoom_axis_lim], y in [-1, zoom_axis_lim] (au)
ref_arrow_frac = 1/3 # reference direction arrow length, as a fraction of each row's axis limit (5 au on the top row)
save_name = "XY_tracer_traj_ref.pdf"

Traj_pickles = ['/g/data/ek9/rlk100/RAMSES/Analysis/Tracer_particle_analysis/Event_2/tracer_trajectory.pkl', '/g/data/ek9/rlk100/RAMSES/Analysis/Tracer_particle_analysis/Event_3/tracer_trajectory.pkl', '/g/data/ek9/rlk100/RAMSES/Analysis/Tracer_particle_analysis/Event_4/tracer_trajectory.pkl', '/g/data/ek9/rlk100/RAMSES/Analysis/Tracer_particle_analysis/Event_5/tracer_trajectory.pkl']

# Colour scale for normalised time, shared by all panels and the colourbar
cmap = plt.get_cmap('plasma')
norm = mpl.colors.Normalize(vmin=0, vmax=1)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])

# Top row: the wide view; bottom row: the same trajectories zoomed in to the star
row_lims = [axis_lim, zoom_axis_lim]
row_alphas = [0.5, 0.25] # trajectory arrow alpha for the top and bottom rows
fig, axs = plt.subplots(ncols=4, nrows=2, figsize=(two_col_width, 0.8*single_col_width), sharex='row', sharey='row')
plt.subplots_adjust(wspace=0.0, hspace=0.25)

for pickle_it, Traj_pickle in enumerate(Traj_pickles):
    Tracer_parallel, Tracer_perpendicular = None, None
    if os.path.isfile(Traj_pickle):
        file = open(Traj_pickle, 'rb')
        Time_array, Tracer_parallel, Tracer_perpendicular = pickle.load(file)
        file.close()

        Tracer_parallel = -1 * np.array(Tracer_parallel).T
        Tracer_perpendicular = np.array(Tracer_perpendicular).T

        # One colour per trajectory step, from the start (0) to the end (1) of the event
        N = len(Tracer_parallel[0])-1
        colors = cmap(np.linspace(0, 1, N))

    for row_it, lim in enumerate(row_lims):
        ax = axs[row_it, pickle_it]

        if Tracer_parallel is not None:
            for tracer_it in range(len(Tracer_parallel)):
                for pit in range(1, len(Tracer_parallel[tracer_it])):
                    ax.add_patch(mpatches.FancyArrowPatch((Tracer_parallel[tracer_it][pit-1], Tracer_perpendicular[tracer_it][pit-1]), (Tracer_parallel[tracer_it][pit], Tracer_perpendicular[tracer_it][pit]), color=colors[pit-1], linewidth=0.5, arrowstyle='->', shrinkA=0.0, shrinkB=0.0, alpha=row_alphas[row_it], mutation_scale=mutation_scale))

        # Star at the origin, its accretion radius and the reference direction arrow
        ax.scatter(0, 0, marker='*', color='cyan', s=100, edgecolor='k', zorder=3)
        ax.add_patch(mpatches.Circle([0, 0], 0.79, fill=False, edgecolor='k'))
        ax.add_patch(mpatches.FancyArrowPatch((0, 0), (ref_arrow_frac*lim, 0), mutation_scale=mutation_scale, color='k', linewidth=linewidth))
        ax.set_xlim([-1*lim, lim])
        ax.set_ylim([-1, lim])
        ax.set_aspect('equal')

        # Inward black ticks on all four sides of every panel
        ax.tick_params(axis='both', which='major', direction='in', color='k', top=True, right=True, labelsize=font_size)
        ax.set_title("Event "+str(pickle_it+2), x=0.22, y=-0.05, fontsize=font_size)

        if pickle_it > 0:
            plt.setp(ax.get_yticklabels(), visible=False)
        else:
            ax.set_ylabel(r'Distance$_\perp$ (au)', labelpad=0, fontsize=font_size)
        ax.set_xlabel(r'Distance$_\parallel$ (au)', labelpad=-1, fontsize=font_size)
        # Hide the right-most x tick label so it doesn't overlap the next panel's left-most one
        plt.setp(ax.get_xticklabels()[-1], visible=False)

# Colourbar to the right of both rows. The equal aspect only sets the final panel positions at
# draw time, so draw first and place the colourbar from the actual positions.
fig.canvas.draw()
top_pos, bottom_pos = axs[0, -1].get_position(), axs[1, -1].get_position()
cax = fig.add_axes([top_pos.x1 + 0.01, bottom_pos.y0, 0.01, top_pos.y1 - bottom_pos.y0])
cbar = plt.colorbar(sm, cax=cax)
cbar.ax.tick_params(direction='in', labelsize=font_size)
cbar.set_label(r"Time Normalised", rotation=270, labelpad=12, fontsize=font_size)

plt.savefig(save_name, bbox_inches='tight', pad_inches=0.03)
print('saved', save_name)
