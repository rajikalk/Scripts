import yt
#yt.enable_parallelism()
import glob
import numpy as np
import sys
import os
import my_ramses_module as mym
from mpi4py.MPI import COMM_WORLD as CW
import pickle
import argparse
from pyramses import rsink
import yt.units
from yt.units import g, s, cm, Lsun
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
import matplotlib.cm as cm

matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

rank = CW.Get_rank()
size = CW.Get_size()
if rank == 0:
    print("size =", size)

parser = argparse.ArgumentParser()
parser.add_argument("-data_dirs", "--data_directories", nargs='+',
                    default=['/home/100/rlk100/gdata/RAMSES/Zoom-in_CPH_sims/Sink_45/Level_19/Level_20/data/'],
                    help="Data directories whose stars.dat to read (one pickle each). Pass "
                         "/home/100/rlk100/rlk/RAMSES/Zoom-in/ with -walk to process every */data directory under it, as before.")
parser.add_argument("-walk", "--walk_directories", action='store_true',
                    help="Treat the -data_dirs entries as top directories and process every */data directory beneath them")
args = parser.parse_args()

if args.walk_directories:
    Cleaned_dirs = []
    for top_dir in args.data_directories:
        for sim_dir in [x[0] for x in os.walk(top_dir)]:
            if sim_dir[-4:] == 'data':
                Cleaned_dirs.append(sim_dir)
else:
    Cleaned_dirs = [os.path.join(d, '') for d in args.data_directories]
if rank == 0:
    print("Processing", len(Cleaned_dirs), "data directories:", Cleaned_dirs)

# Per-snapshot vectors, stored as (N, 3) arrays (positions in au, velocities in km/s)
VECTOR_KEYS = ['position', 'velocity', 'closest_position', 'closest_velocity', 'relative_velocity']

def new_particle_data():
    particle_data = {}
    for key in ['time', 'mass', 'mdot', 'separation', 'eccentricity', 'closest_sink', 'closest_mass', 'closest_mdot', 'semimajor_axis']:
        particle_data[key] = np.array([])
    for key in VECTOR_KEYS:
        particle_data[key] = np.empty((0, 3))
    return particle_data

# Everything in particle_data is saved as plain floats (no yt/unyt units, which newer unyt refuses to
# np.append onto plain arrays) in these units:
#   time [yr since sink formation], mass/closest_mass [Msun], mdot/closest_mdot [Msun/yr],
#   separation/semimajor_axis/position/closest_position [au], velocities [km/s], eccentricity [-]
def to_float(x, unit):
    """Plain float of a yt/unyt scalar or 1-element array, in unit. Plain numbers are taken as already in unit."""
    if hasattr(x, 'in_units'):
        x = x.in_units(unit).value
    return float(np.ravel(x)[0])

def strip_units(particle_data):
    """Drop any units left on arrays by pickles written with an older unyt (values are already in the units above)."""
    return {key: np.asarray(value) for key, value in particle_data.items()}

save_dir_top = "./"

units_override = {"length_unit":(4.0,"pc"), "velocity_unit":(0.18, "km/s"), "time_unit":(685706129102738.9, "s")}
units_override.update({"mass_unit":(2998,"Msun")})
units_override.update({"density_unit":(units_override['mass_unit'][0]/units_override['length_unit'][0]**3, "Msun/pc**3")})

units={}
for key in units_override.keys():
    units.update({key:yt.YTQuantity(units_override[key][0], units_override[key][1])})
del units_override

rit = -1
for path in Cleaned_dirs:
    rit = rit + 1
    if rit == size:
        rit = 0
    if rank == rit:
        sink_ind = int(path.split('Sink_')[-1].split('/')[0])
        if sink_ind == 101:
            sink_ind = 102
        pickle_name = 'particle_data_'+str(sink_ind)
        if "Event_restart" in path:
            save_dir = save_dir_top + 'Starting_from_event/'
        else:
            save_dir = save_dir_top
        if os.path.exists(save_dir) == False:
            os.mkdir(save_dir)
        if "Level" in path:
            lvl_int = path.split('Level_')[-1].split('/')[0]
            pickle_name = pickle_name + "_" + lvl_int
        pickle_name = pickle_name + ".pkl"
        print("Updating pickle for sim", path, "on rank", rank)

        updating = False
        loaded_sink_data = None   # so nothing is carried over from the previous directory
        
        if os.path.isfile(save_dir + pickle_name):
            try:
                print("reading", save_dir + pickle_name)
                file_open = open(save_dir + pickle_name, 'rb')
                particle_data, counter, sink_ind, sink_form_time = pickle.load(file_open)
                file_open.close()
                particle_data = strip_units(particle_data)
                counter = int(counter)
                print("Reading particle data")
                loaded_sink_data = rsink(datadir=path, all=True)
                if counter < len(loaded_sink_data):
                    updating = True
                    print('pickle data is not up to date! Updating...')
                #del loaded_sink_data
            except:
                os.system('cp '+save_dir + pickle_name.split('.pkl')[0]+'_tmp.pkl '+save_dir + pickle_name)
                print("reading", save_dir + pickle_name)
                file_open = open(save_dir + pickle_name, 'rb')
                particle_data, counter, sink_ind, sink_form_time = pickle.load(file_open)
                file_open.close()
                particle_data = strip_units(particle_data)
                counter = int(counter)
                print("Reading particle data")
                try:
                    loaded_sink_data = rsink(datadir=path, all=True)
                    if counter < len(loaded_sink_data):
                        updating = True
                        print('pickle data is not up to date! Updating...')
                except:
                    print("NO SINK DATA FOR", path, "ON RANK", rank)
                    updating = False
                #del loaded_sink_data
        else:
            updating = True
            particle_data = new_particle_data()
            try:
                print("Loading sink particle data")
                loaded_sink_data = rsink(datadir=path, all=True)
            except:
                print("NO SINK DATA FOR", path, "ON RANK", rank)
                updating = False
            #particle_data.update({'secondary_position':[]})
            #particle_data.update({'secondary_velocity':[]})
            
            counter = 0
            sink_form_time = 0
            
        # Pickles made before positions/velocities were saved have to be rebuilt from the first snapshot
        if 'particle_data' in locals() and any(np.shape(particle_data.get(key, []))[1:] != (3,) for key in VECTOR_KEYS):
            print(save_dir + pickle_name, "has no sink positions/velocities saved - rebuilding it from the first snapshot")
            if loaded_sink_data is None:
                try:
                    loaded_sink_data = rsink(datadir=path, all=True)
                except:
                    print("NO SINK DATA FOR", path, "ON RANK", rank)
            if loaded_sink_data is not None:
                particle_data = new_particle_data()
                counter = 0
                sink_form_time = 0
                updating = True

        if updating == True:
            loaded_sink_data = loaded_sink_data[counter:]

            print("starting to update pickles, current counter=", counter)
            while len(loaded_sink_data)>0:
                sink_data = loaded_sink_data[0]
                loaded_sink_data = loaded_sink_data[1:]
                counter = counter + 1
                if np.remainder(counter, 100) == 0:
                    try:
                        os.remove(save_dir + pickle_name)
                    except:
                        print("pickle files doesn't exist yet")
                    file = open(save_dir + pickle_name, 'wb')
                    pickle.dump((particle_data, counter, sink_ind, sink_form_time), file, protocol=pickle.HIGHEST_PROTOCOL)
                    file.close()
                    os.system('cp '+save_dir + pickle_name + ' ' + save_dir+pickle_name.split('.pkl')[0]+'_tmp.pkl')
                    print('read', counter, 'snapshots of sink particle data, and saved pickle')
                    
                    #make progress plots
                    '''
                    if len(particle_data['mass'])>0:
                        f_acc = 0.5
                        radius = yt.YTQuantity(2.0, 'rsun')
                        #M_dot = accretion(sink_inds, global_ind)
                        #M = yt.YTArray(global_data['m'][global_ind,sink_inds]*units['mass_unit'].in_units('msun'), 'Msun')
                        m_dot = yt.YTArray(particle_data['mdot']).in_units('g/s')
                        mass = yt.YTArray(particle_data['mass']).in_units('g')
                        L_acc = f_acc * (yt.units.gravitational_constant_cgs * mass * m_dot)/radius.in_units('cm')
                        L_tot = L_acc.in_units('Lsun')

                        Mag = -2.5*np.log10(L_tot)

                        plt.clf()
                        for part_it in range(2):
                            if part_it == 0:
                                plt.plot(particle_data['time'], Mag.T[part_it], label="Sink "+str(particle_data['particle_tag'][part_it]))
                            else:
                                plt.plot(particle_data['time'], Mag.T[part_it], label="Nearest_sink")
                        plt.gca().invert_yaxis()
                        plt.xlabel('Time (yr)')
                        plt.xlim()
                        plt.ylabel('Magnitude (M$_{bol}$)')
                        plt.legend()
                        plt.title('Sink no ' + str(sink_ind))
                        plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_magnitude_vs_time_sink.png')

                        plt.clf()
                        for part_it in range(2):
                            if part_it == 0:
                                plt.plot(particle_data['time'], L_tot.T[part_it], label="Sink "+str(particle_data['particle_tag'][part_it]))
                            else:
                                plt.plot(particle_data['time'], L_tot.T[part_it], label="Nearest_sink")
                        plt.xlabel('Time (yr)')
                        plt.xlim()
                        plt.legend()
                        plt.ylabel('Luminosity (Lsun)')
                        plt.title('Sink no ' + str(sink_ind))
                        plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_luminosity_vs_time_sink.png')


                        plt.clf()
                        for part_it in range(2):
                            if part_it == 0:
                                # Accretion rates are plotted x2 to undo the 50% accretion fudge factor from the turbulent ISM sims, which should have been removed for the zoom-ins
                                plt.semilogy(particle_data['time'], 2*np.array(particle_data['mdot']).T[part_it], label="Sink "+str(particle_data['particle_tag'][part_it]))
                            else:
                                plt.semilogy(particle_data['time'], 2*np.array(particle_data['mdot']).T[part_it], label="Nearest_sink")
                        plt.xlabel('Time (yr)')
                        plt.xlim()
                        plt.legend()
                        plt.ylabel('Accretion rate (Msun/yr)')
                        plt.title('Sink no ' + str(sink_ind))
                        plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_accretion_vs_time_sink.png')

                        plt.clf()
                        for part_it in range(2):
                            if part_it == 0:
                                plt.plot(particle_data['time'], np.array(particle_data['mass']).T[part_it], label="Sink "+str(particle_data['particle_tag'][part_it]))
                            else:
                                plt.plot(particle_data['time'], np.array(particle_data['mass']).T[part_it], label="Nearest_sink")
                        plt.xlabel('Time (yr)')
                        plt.xlim()
                        plt.legend()
                        plt.ylabel('Mass (Msun)')
                        plt.title('Sink no ' + str(sink_ind))
                        plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_mass_vs_time_sink.png')

                        L = yt.YTQuantity(4, 'pc')
                        curr_dir = os.getcwd()
                        if 'Level' not in curr_dir:
                            refinement = 18
                        else:
                            refinement = int(curr_dir.split('Level_')[-1][:2])
                        d_min = L.in_units('au')/(2**refinement)
                        plt.clf()
                        plt.semilogy(particle_data['time'], particle_data['separation'])
                        plt.axhline(y=8*d_min, color='r', linestyle=':')
                        plt.axhline(y=4*d_min, color='r', linestyle='--')
                        plt.axhline(y=d_min, color='r')
                        plt.xlabel('Time (yr)')
                        plt.xlim()
                        plt.ylabel('Separation (au)')
                        plt.title('Sink no ' + str(sink_ind) + " with companion tags " + str(particle_data['particle_tag'][1:]))
                        plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_separation_vs_time_sink.png')
                '''
                if len(sink_data['u']) > sink_ind:
                    if sink_form_time == 0:
                        sink_form_time = sink_data['tcreate'][sink_ind]*units['time_unit'].in_units('yr')
                    time_val = sink_data['snapshot_time']*units['time_unit'].in_units('yr') - sink_form_time
                    particle_data['time'] = np.append(particle_data['time'], to_float(time_val, 'yr'))
                    
                    particle_mass = yt.YTArray(sink_data['m'][np.array([sink_ind])]*units['mass_unit'].in_units('msun'), 'msun')
                    particle_data['mass'] = np.append(particle_data['mass'], to_float(particle_mass, 'Msun'))
                    
                    d_mass = sink_data['dm'][np.array([sink_ind])]*units['mass_unit'].in_units('msun')
                    d_time = (sink_data['snapshot_time'] - sink_data['tflush'])*units['time_unit'].in_units('yr')
                    acc_val = d_mass/d_time
                    if acc_val == 0:
                        acc_val =1.e-12
                    particle_data['mdot'] = np.append(particle_data['mdot'], to_float(acc_val, 'Msun/yr'))
                    
    
                    position = yt.YTArray(np.array([sink_data['x'][sink_ind], sink_data['y'][sink_ind], sink_data['z'][sink_ind]])*units['length_unit'].in_units('au'), 'au')
                    velocity = yt.YTArray(np.array([sink_data['ux'][sink_ind], sink_data['uy'][sink_ind], sink_data['uz'][sink_ind]])*units['velocity_unit'].in_units('km/s'), 'km/s')
                    dx = sink_data['x']*units['length_unit'].in_units('au') - position[0]
                    dy = sink_data['y']*units['length_unit'].in_units('au') - position[1]
                    dz = sink_data['z']*units['length_unit'].in_units('au') - position[2]
                    sep = np.sqrt(dx**2 + dy**2 + dz**2)
                    #del dx, dy, dz
                    closest_ind = np.argsort(sep)[1]
                    particle_data['closest_sink'] = np.append(particle_data['closest_sink'], float(closest_ind))
                    separation = sep[closest_ind]
                    particle_data['separation'] = np.append(particle_data['separation'], to_float(separation, 'au'))
                    #del sep
                    
                    other_mass = yt.YTArray(sink_data['m'][np.array([closest_ind])]*units['mass_unit'].in_units('msun'), 'msun')
                    d_mass = sink_data['dm'][np.array([closest_ind])]*units['mass_unit'].in_units('msun')
                    d_time = (sink_data['snapshot_time'] - sink_data['tflush'])*units['time_unit'].in_units('yr')
                    acc_val = d_mass/d_time
                    if acc_val == 0:
                        acc_val =1.e-12
                    particle_data['closest_mass'] = np.append(particle_data['closest_mass'], to_float(other_mass, 'Msun'))
                    particle_data['closest_mdot'] = np.append(particle_data['closest_mdot'], to_float(acc_val, 'Msun/yr'))
                    
                    if np.isnan(closest_ind) == False:
                        other_pos = yt.YTArray(np.array([sink_data['x'][closest_ind], sink_data['y'][closest_ind], sink_data['z'][closest_ind]])*units['length_unit'].in_units('au'), 'au')
                        other_vel = yt.YTArray(np.array([sink_data['ux'][closest_ind], sink_data['uy'][closest_ind], sink_data['uz'][closest_ind]])*units['velocity_unit'].in_units('km/s'), 'km/s')
                        
                        CoM_pos = (position*particle_mass + other_pos*other_mass)/(particle_mass + other_mass)
                        CoM_vel = (velocity*particle_mass + other_vel*other_mass)/(particle_mass + other_mass)
                    
                        CoM_vel = (velocity*particle_mass + other_vel*other_mass)/(particle_mass + other_mass)
                        
                        particle_data['position'] = np.vstack([particle_data['position'], position.in_units('au').value])
                        particle_data['velocity'] = np.vstack([particle_data['velocity'], velocity.in_units('km/s').value])
                        particle_data['closest_position'] = np.vstack([particle_data['closest_position'], other_pos.in_units('au').value])
                        particle_data['closest_velocity'] = np.vstack([particle_data['closest_velocity'], other_vel.in_units('km/s').value])
                        particle_data['relative_velocity'] = np.vstack([particle_data['relative_velocity'], (other_vel - velocity).in_units('km/s').value])

                        Cand_vel_rel_to_com = velocity - CoM_vel
                        Other_vel_rel_to_com = other_vel - CoM_vel
                        
                        Cand_pos_rel_to_com = position - CoM_pos
                        Other_pos_rel_to_com = other_pos - CoM_pos
                        
                        Cand_rel_speed_to_com = np.sqrt(np.sum((Cand_vel_rel_to_com)**2))
                        Other_rel_speed_to_com = np.sqrt(np.sum((Other_vel_rel_to_com)**2))
                    
                        reduced_mass = (particle_mass*other_mass)/(particle_mass+other_mass)
                        E_pot = (-1*(yt.units.gravitational_constant_cgs*particle_mass*other_mass)/separation.in_units('cm')).in_units('erg')
                        E_kin = (0.5*particle_mass*Cand_rel_speed_to_com**2 + 0.5*other_mass*Other_rel_speed_to_com**2).in_units('erg')
                        epsilon = (E_pot + E_kin)/reduced_mass.in_units('g')
                        Cand_r_x_v = yt.YTArray(np.cross(Cand_pos_rel_to_com.in_units('cm'), Cand_vel_rel_to_com.in_units('cm/s')), 'cm**2/s')
                        Other_r_x_v = yt.YTArray(np.cross(Other_pos_rel_to_com.in_units('cm'), Other_vel_rel_to_com.in_units('cm/s')), 'cm**2/s')
                        L = particle_mass.in_units('g')*Cand_r_x_v + other_mass.in_units('g')*Other_r_x_v
                        L_tot = np.sqrt(np.sum(L**2))
                        h_val = L_tot/reduced_mass.in_units('g')
                        e = np.sqrt(1 + (2.*epsilon*h_val**2.)/((yt.units.gravitational_constant_cgs*(particle_mass.in_units('g')+other_mass.in_units('g')))**2.))
                        semimajor_a = ((-1*(yt.units.gravitational_constant_cgs*(particle_mass.in_units('g')+other_mass.in_units('g')))/epsilon.in_units('km**2/s**2'))/2).in_units('au')
                    else:
                        e = np.nan
                        semimajor_a = np.nan
                        for key in VECTOR_KEYS:
                            particle_data[key] = np.vstack([particle_data[key], np.full(3, np.nan)])
                    particle_data['eccentricity'] = np.append(particle_data['eccentricity'], to_float(e, 'dimensionless'))
                    particle_data['semimajor_axis'] = np.append(particle_data['semimajor_axis'], to_float(semimajor_a, 'au'))
                
            #write lastest pickle
            file = open(save_dir + pickle_name, 'wb')
            pickle.dump((particle_data, counter, sink_ind, sink_form_time), file, protocol=pickle.HIGHEST_PROTOCOL)
            file.close()
            os.system('cp '+save_dir + pickle_name + ' '+save_dir+pickle_name.split('.pkl')[0]+'_tmp.pkl')
            print('read', counter, 'snapshots of sink particle data, and saved pickle')

        if 'particle_data' not in locals():
            file_open = open(save_dir + pickle_name, 'rb')
            particle_data, counter, sink_ind, sink_form_time = pickle.load(file_open)
            file_open.close()

        if len(particle_data['mass'])>0:
            f_acc = 0.5
            radius = yt.YTQuantity(2.0, 'rsun')
            #M_dot = accretion(sink_inds, global_ind)
            #M = yt.YTArray(global_data['m'][global_ind,sink_inds]*units['mass_unit'].in_units('msun'), 'Msun')
            m_dot = yt.YTArray(particle_data['mdot'], 'msun/yr').in_units('g/s')
            mass = yt.YTArray(particle_data['mass'], 'msun').in_units('g')
            L_acc = f_acc * (yt.units.gravitational_constant_cgs * mass * m_dot)/radius.in_units('cm')
            L_tot = L_acc.in_units('Lsun')

            Mag = -2.5*np.log10(L_tot)
            
            m_dot_c = yt.YTArray(particle_data['closest_mdot'], 'msun/yr').in_units('g/s')
            mass_c = yt.YTArray(particle_data['closest_mass'], 'msun').in_units('g')
            L_acc_c = f_acc * (yt.units.gravitational_constant_cgs * mass_c * m_dot_c)/radius.in_units('cm')
            L_tot_c = L_acc_c.in_units('Lsun')

            Mag_c = -2.5*np.log10(L_tot_c)

            plt.clf()
            plt.plot(particle_data['time'], Mag, label="Sink "+str(sink_ind))
            plt.plot(particle_data['time'], Mag_c, label="Nearest_sink")
            plt.gca().invert_yaxis()
            plt.xlabel('Time (yr)')
            plt.xlim()
            plt.ylabel('Magnitude (M$_{bol}$)')
            plt.legend()
            plt.title('Sink no ' + str(sink_ind))
            plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_magnitude_vs_time_sink.png')

            plt.clf()
            plt.plot(particle_data['time'], L_tot, label="Sink "+str(sink_ind))
            plt.plot(particle_data['time'], L_tot_c, label="Nearest_sink")
            plt.xlabel('Time (yr)')
            plt.xlim()
            plt.legend()
            plt.ylabel('Luminosity (Lsun)')
            plt.title('Sink no ' + str(sink_ind))
            plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_luminosity_vs_time_sink.png')


            plt.clf()
            plt.semilogy(particle_data['time'], 2*np.array(particle_data['mdot']), label="Sink "+str(sink_ind))
            plt.semilogy(particle_data['time'], 2*np.array(particle_data['closest_mdot']), label="Nearest_sink")
            plt.xlabel('Time (yr)')
            plt.xlim()
            plt.legend()
            plt.ylabel('Accretion rate (Msun/yr)')
            plt.title('Sink no ' + str(sink_ind))
            plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_accretion_vs_time_sink.png')

            plt.clf()
            plt.plot(particle_data['time'], np.array(particle_data['mass']), label="Sink "+str(sink_ind))
            plt.plot(particle_data['time'], np.array(particle_data['closest_mass']), label="Nearest_sink")
            plt.xlabel('Time (yr)')
            plt.xlim()
            plt.legend()
            plt.ylabel('Mass (Msun)')
            plt.title('Sink no ' + str(sink_ind))
            plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_mass_vs_time_sink.png')

            L = yt.YTQuantity(4, 'pc')
            curr_dir = os.getcwd()
            if 'Level' not in curr_dir:
                refinement = 18
            else:
                refinement = int(curr_dir.split('Level_')[-1][:2])
            d_min = L.in_units('au')/(2**refinement)
            plt.clf()
            plt.semilogy(particle_data['time'], particle_data['separation'])
            plt.axhline(y=8*d_min, color='r', linestyle=':')
            plt.axhline(y=4*d_min, color='r', linestyle='--')
            plt.axhline(y=d_min, color='r')
            plt.xlabel('Time (yr)')
            plt.xlim()
            plt.ylabel('Separation (au)')
            unique_comps = np.unique(particle_data['closest_sink'], return_index=True)[0][np.argsort(np.unique(particle_data['closest_sink'], return_index=True)[1])]
            plt.title('Sink no ' + str(sink_ind) + " with companion tags " + str(unique_comps))
            plt.savefig(save_dir +pickle_name.split('.pkl')[0].split('data_')[-1]+'_separation_vs_time_sink.png')

