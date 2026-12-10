# Input (optional)
import sys
args = sys.argv
import os


# Solving
import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.optimize import newton, root

# Post-processing/plotting
from matplotlib import pyplot as plt
plt.rcParams['axes.grid'] = True
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter


import calc_backend
from calc_backend import *

#### ---- User Configuration ---- ####
option = BWR # 1 for PWR, 2 for BWR
if (len(args) > 1):
    if args[1] in ['1', 'PWR', 'pwr', 'p']:
        option = PWR
    elif args[1] in ['2', 'BWR', 'bwr', 'b']:
        option = BWR
    else:
        raise ValueError(f"Invalid reactor type {args[1]}")

SAVE = 1
SHOW = 2
fig_option = SAVE
FIG_DIR = './fig/'

calc_backend.PRINT_DEBUG = False

#### -END User Configuration ---- ####


os.makedirs(FIG_DIR, exist_ok=True)

def launch_plot(key, clear=True):
    typestr = "BWR" if option == BWR else "PWR"
    plt.title(typestr)
    if fig_option == SHOW:
        plt.show()
    elif fig_option == SAVE:
        fpath = f"{FIG_DIR}{typestr.lower()}_{key}.png"
        plt.savefig(fpath, dpi=300, bbox_inches="tight", pad_inches=0.2)
        # plt.savefig(fpath, dpi=300, bbox_inches="tight", pad_inches=0.4)
        if clear: plt.clf()


## Variation

base_config = Config(option)

n = 500
dz = base_config.H / n

## Main solve
#0, 1,  2,    3,     4,   5,    6,  7, 8
z, Tf, Tw, Tgap, Tfuel, Tcl, Tsat, χe, P, DNBR = solve_distributions(base_config, n)

qpp_max = calc_qppmax(base_config.P0)
qpp = q_lin(base_config.qp0, base_config.H, z) / base_config.Pheat

BWR_qpp_max = calc_qppmax(7.5*1e6)

IDX_TCL = 5
IDX_χE = 7
IDX_Z = 0
IDX_Tf = 1
IDX_Tw = 2



## A1: Mesh convergence
n_sweep = [5, 16, 50, 160, 500]
# n_sweep = [16, 50, 160, 500]
n_results = [solve_distributions(base_config, ni) for ni in n_sweep]

for i, ni in enumerate(n_sweep):
    res = n_results[i]
    zi = res[IDX_Z]
    Twi = res[IDX_Tw]

    plt.plot(Twi-K(0), zi, c=f'C{i}')
    Tfi = res[IDX_Tf]

    plt.plot(Tfi-K(0), zi, c=f"C{i}", linestyle='--')
plt.xlabel("T (⁰C)")
plt.ylabel("z (m)")

custom_lines = [
    Line2D([0], [0], color=f'C{i}', label=f"n = {n}") for i, n in enumerate(n_sweep)
] + [
    Line2D([0], [0], color='black', label=ls[1], linestyle=ls[0]) for ls in [
        ("-", "Wall"), 
        ("--", "Fluid")
    ]
]
# print(f"Custom lines: {custom_lines}")
plt.legend(handles=custom_lines, loc='upper left')
# fig, ax = plt.subplots()
# ax.legend(handles=custom_lines)
launch_plot('sweep_n')





## Parameter sweeps
def plot_χe_Tcl(params, param_label, param_key, results):
    fig, ax1 = plt.subplots()

    color = 'tab:red'
    ax1.set_xlabel(param_label)
    ax1.set_ylabel('χe at outlet (-)', color=color)

    
    ax1.scatter(params, [res[IDX_χE][-1] for res in results], color=color, marker='+')
    ax1.tick_params(axis='y', labelcolor=color)

    ax2 = ax1.twinx()  # instantiate a second Axes that shares the same x-axis

    color = 'tab:blue'
    ax2.set_ylabel('Peak $T_{cl}$ (⁰C)', color=color)  # we already handled the x-label with ax1
    ax2.scatter(params, [max(res[IDX_TCL]) - K(0) for res in results], color=color, marker='o', facecolors='none')
    ax2.tick_params(axis='y', labelcolor=color)

    fig.tight_layout()  # otherwise the right y-label is slightly clipped
    # plt.show()
    launch_plot(f"sweep_{param_key}")

    return fig, ax1, ax2

def conf_custom(name, val):
    conf = Config(PWR)
    conf.__setattr__(name, val)
    conf.recalc_secondaries()
    return conf


P0_sweep = [P[0]*(P_MPa/15) for P_MPa in [13, 14, 14.5, 15, 15.5, 16, 16.5, 17]]
dT_sweep = [-50, -35, -25, -15, -5, 0, 5, 15, 25, 35, 50]
dT_sweep = [-50, -35, -25, -15, -5, 0, 5]
Tf0_sweep = [base_config.Tf0 + dT for dT in dT_sweep]
# clad_sweep = [base_config.Drod * mod for mod in [0.95, 0.96, 0.97, 0.98, 0.99, 1, 1.01, 1.02, 1.03, 1.04, 1.05]]

G_sweep = [base_config.G * mod for mod in [0.9, 0.91, 0.93, 0.95, 1, 1.1, 1.2, 1.3, 1.5, 2]]
qp0_sweep = [base_config.qp0 * mod for mod in [0.7, 0.8, 0.9, 0.91, 0.93, 0.95, 1, 1.1, 1.2, 1.3]]

# H_sweep = [base_config.H*mod for mod in [0.4, 0.6, 0.7, 0.8, 0.9, 0.95, 1, 1.05, 1.0]]
# Pitch_sweep = [base_config.Pitch*mod for mod in [0.98, 1, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5]]#, 1.6, 1.7, 1.8, 2.0, 2.2, 2.4, 3.0]]

P0_results = [solve_distributions(conf_custom('P0', P0), n) for P0 in P0_sweep]
plot_χe_Tcl([P0/1e6 for P0 in P0_sweep], 'Inlet P (MPa)', 'P0', P0_results)

Tf0_results = [solve_distributions(conf_custom('Tf0', Tf0), n) for Tf0 in Tf0_sweep]
plot_χe_Tcl([Tf0-K(0) for Tf0 in Tf0_sweep], 'Inlet Tf (⁰C)', 'Tf0', Tf0_results)

qp0_results = [solve_distributions(conf_custom('qp0', qp0_new), n) for qp0_new in qp0_sweep]
plot_χe_Tcl([qp/1e3 for qp in qp0_sweep], "q'0 (kW / m)", 'qp0', qp0_results)

G_results = [solve_distributions(conf_custom('G', G), n) for G in G_sweep]
plot_χe_Tcl(G_sweep, 'G (kg/m²s)', 'G', G_results)

# print(f"printing sweeps for type {option}")

## Unneeded

# Drod_results = [solve_distributions(conf_custom('Drod', Drod), n) for Drod in clad_sweep]
# plot_χe_Tcl([(Drod - base_config.Dgap) * 100 / 2 for Drod in clad_sweep], 'Clad thickness (cm)', 'clad', Drod_results)

# H_results = [solve_distributions(conf_custom('H', H), n) for H in H_sweep]
# plot_χe_Tcl(H_sweep, 'H (m)', 'H', H_results)

# Pitch_results = [solve_distributions(conf_custom('Pitch', Pitch), n) for Pitch in Pitch_sweep]
# plot_χe_Tcl([Pitch*100 for Pitch in Pitch_sweep], 'Pitch (cm)', "Pitch", Pitch_results)





print(
f'''Maximum Temperatures:
 - Coolant: {max(Tf)-K(0)}
 - Outer Clad: {max(Tw)-K(0)}
 - Inner Clad: {max(Tgap)-K(0)}
 - Outer Fuel: {max(Tfuel)-K(0)}
 - Centerline: {max(Tcl)-K(0)}
''')
plt.plot(Tf-K(0), z, label="Fluid T from χe")
plt.plot(Tw-K(0), z, label="Outer wall T")
plt.plot(Tsat-K(0), z, linestyle='--', label="T$_{sat}$")
plt.xlabel("T (⁰C)")
plt.ylabel("z (m)")
plt.legend()
launch_plot('Tdists_zoom', clear=False)
plt.plot(Tgap-K(0), z, label="Inside clad T")
plt.plot(Tfuel-K(0), z, label="Outside fuel T")
plt.plot(Tcl-K(0), z, label="Fuel Centerline T")

plt.xlabel("T (⁰C)")
plt.ylabel("z (m)")
plt.legend()
# plt.xscale('log')
# plt.show()
launch_plot('Tdists')


## Radial distributions
rad_is = [int(n/4), int(n/2), np.argmax(Tcl)]
print(f"Radial indices: {rad_is}")
labels = ["H/4", "H/2", "Max Tcl"]
keys = ["H4", 'H2', 'zmax']
for li, i in enumerate(rad_is):
    zi = z[i]
    r_clad, T_clad, r_fuel, T_fuel = calc_radial_Ts(base_config, zi, Tw[i])
    plt.plot(r_clad*1e3, T_clad, label=f'Clad', linestyle='--', c=f"C{li}")
    plt.plot(r_fuel*1e3, T_fuel, label=f'Fuel', c=f"C{li}")
    plt.xlabel('r (mm)')
    plt.ylabel(f'T ({labels[li]}) (⁰C)')
    launch_plot(f"rad_{keys[li]}")
    
for li, i in enumerate(rad_is):
    zi = z[i]
    r_clad, T_clad, r_fuel, T_fuel = calc_radial_Ts(base_config, zi, Tw[i])
    plt.plot(r_clad*1e3, T_clad, label=f'Clad ({labels[li]})', linestyle='--', c=f"C{li}")
    plt.plot(r_fuel*1e3, T_fuel, label=f'Fuel ({labels[li]})', c=f"C{li}")


plt.xlabel('r (mm)')
plt.ylabel('T (⁰C)')
plt.legend()
launch_plot('rad_all')

# print(f"χe: {χe}")
plt.plot(χe, z, label="Equilibrium quality χe")
χ = np.array(χe)
χ[np.argwhere(χ<0)] = 0
plt.plot()
if option == BWR:
    i0 = np.argwhere(χe >= 0)[0][0]

    plt.plot(χ, z, label="Quality χ")
    # print(f"Starting from index i0 = {i0}")

    D = 4 * base_config.Af / base_config.Pheat
    χc = calc_χc_CISE4(z[i0:]-z[i0], P[i0], base_config.G, D)
    plt.plot(χc, z[i0:], label='Critical Quality χc')


plt.xlabel("χ (-)")
plt.ylabel("z (cm)")
plt.legend()
# plt.show()
launch_plot('Xe')


plt.plot(P, z, label="Pressure")
plt.xlabel("P (Pa)")
plt.ylabel("z (m)")
plt.legend()
# plt.show()
launch_plot('P')







# plt.plot(chf_uniform/1000, z, label='W3 Uniform CHF')
# plt.plot(chf/1000, z, label='W3 CHF', linestyle='--')
# plt.plot(qpp/1000, z, label='Flux distribution')
# plt.xlabel("q'' (kW / m²)")
# plt.ylabel('z (m)')
# plt.legend()
# plt.show()

# DNBR = calc_PWR_DNBR(P, base_config, χe, z)
mdnbr_i = np.argmin(np.nan_to_num(DNBR, nan=9999))
plt.plot(DNBR, z)
plt.scatter(DNBR[mdnbr_i], z[mdnbr_i], label=f"MDNBR: ({DNBR[mdnbr_i]:.2f}, {z[mdnbr_i]:.2f} m)")
# plt.plot(qpp, z)
plt.xlabel('DNBR (-)')
plt.ylabel('z (m)')
plt.legend()
# plt.show()
launch_plot('dnbr')


## BWR only: density, void fraction, critical power ratio

if option == BWR:
    i0 = np.argwhere(χe >= 0)[0][0]

    ρ = np.ones(n) * base_config.ρ
    # print(f"Base rho: {ρ}")
    ρ[i0:] = np.array([1/satrρP(P[i], χe[i]) for i in range(i0, n)])
    plt.plot(ρ, z)
    plt.xlabel('Density (kg/m3)')
    plt.ylabel('z (m)')
    launch_plot('rho')

    α = np.zeros(n)
    χ = χe[i0:]
    ρf, ρg = [1/satrρP(P[0], χi) for χi in [0, 1]]
    α[i0:] = 1 / (1 + ((1-χ)/χ) * (ρg/ρf))   
    plt.plot(α, z)
    plt.xlabel("Void fraction (-)")
    plt.ylabel('z (m)')
    launch_plot('vf') 



    D = 4 * base_config.Af / base_config.Pheat
    χc = calc_χc_CISE4(z, P[0], base_config.G, D) # Just use overall pressure frankly it's pretty close to constant



    qp0_base = base_config.qp0
    alph = [1, 1.5]
    full_alphs = [a for a in alph]
    full_results = [solve_distributions(conf_custom('qp0', qp0_base*a), n) for a in alph]

    min_i0 = np.argwhere(full_results[1][IDX_χE] >= 0)[0][0]
    for i, res in enumerate(full_results):
        a = full_alphs[i]
        χe_a = res[IDX_χE]
        i0 = np.argwhere(χe_a >= 0)[0][0] - 1
        # max_i0 = max(max_i0, i0)
        plt.plot(χe_a[i0:], z[i0:]-z[i0], label=f'α={a:.3f}')
    for i in range(8):
        mid_a = np.sqrt(alph[0]*alph[1])
        mid_res = solve_distributions(conf_custom('qp0', qp0_base*mid_a), n)
        χe_a = mid_res[IDX_χE]

        i0 = np.argwhere(χe_a >= 0)[0][0] - 1

        # max_i0 = max(max_i0, i0)


        if (np.any(χe_a[i0:] > χc[:n-i0])): # If middle is too high power, make it the new max
            alph[1] = mid_a
        else:
            alph[0] = mid_a
            plt.plot(χe_a[i0:], z[i0:]-z[i0], label=f'α={mid_a:.3f}')

    # print(f"min i0: {min_i0 }")
    plt.plot(χc[:n-min_i0], z[:n-min_i0], label='χc')
    plt.xlabel('χ (-)')
    plt.ylabel('Lb (m)')
    plt.legend()
    launch_plot('CPR')
    # plt.show()


quit()