

from CoolProp.CoolProp import PropsSI
import numpy as np
from matplotlib import pyplot as plt
from scipy.optimize import newton

## Debugging
PRINT_DEBUG = True
def dbprint(str):
    if PRINT_DEBUG:
        print(str)

WATER = 'IF97::Water'

PI = 3.141592653589
K0C = 273.15
Pa_1ATM = 101_325
P_CRIT_WATER = 22.064 * 1e6 # MPa -> Pa
M_WATER = 18.05 # g / mol

def K(C):
    return C + K0C
T_SAT = PropsSI('T', 'P', Pa_1ATM, 'Q', 0.5, WATER)



m_base = 2 #kg / s
mu = PropsSI('VISCOSITY', 'T', K(50), 'P', Pa_1ATM, WATER) # Pa s -> kg/m/s
# print(f"Viscosity: {mu} kg/mg/s")
rho = PropsSI('D', 'T', K(50), 'P', Pa_1ATM, WATER) # kg / m³
# print(f"Density: {rho} kg / m³")
Pr = PropsSI('PRANDTL', 'T', K(50), 'P', Pa_1ATM, WATER)
cp = PropsSI('CPMASS', 'T', K(50), 'P', Pa_1ATM, WATER) # J / kg Ka


def calc_Re(D, G, mu):
    Re = G*D / mu
    return Re

def calc_f_1ph(Re):
    return 0.316*(Re**-0.25)

def calc_dP(G, drρdz, f, A, Pwet, ρ, g):
    # Assuming f is a Darcy friction factor, which is 4 times higher than a fanning friction factor
    return -((G**2)*drρdz + 0.5*f*(G**2)*Pwet/(ρ*A)/4 + ρ*g)
    # return -(0 + ρ*g)

def calc_dχedz(hfg, qlin, Af, G, dhfdP, χe, dhfgdP, dPdz):
    return (qlin/(Af*G) - ((dhfdP + χe*dhfgdP)*dPdz)) / hfg 

def propPT(key, P, T):
    fudge = 0.1
    if (abs(T - T_SAT) < fudge): return PropsSI(key, 'P', P, 'Q', 0, WATER)
    return PropsSI(key, 'P', P, 'T', T, WATER)

def fgSatPropP(key, P):
    fProp = PropsSI(key, 'P', P, 'Q', 0, WATER)
    gProp = PropsSI(key, 'P', P, 'Q', 1, WATER)
    return fProp, gProp

def satPropP(key, P, χ):
    fP, gP = fgSatPropP(key, P)
    return χ*gP + (1-χ)*fP


'''
Calcuates Nu_D using the Dittus-Bolter correlation.
This is designed for flow within a smooth circular tube, but in this case we assume it may apply to the flow around repeating tubes.

ASSUMES HEATING CONDITIONS, SUBCOOLED FLUID.
'''
def calc_Nu_DB(Re, Pr):
    n = 0.4 # HEATING
    return 0.023 * (Re**0.8) * (Pr**n)

'''
Assumes subcooled fluid
'''
def calc_h_DB(Re, L, P, T):
    Pr = propPT('PRANDTL', P, T)
    Nu = calc_Nu_DB(Re, Pr)
    k = propPT('CONDUCTIVITY', P, T)
    # Nu = hL/k
    # -> h = Nu k / L
    return Nu*k / L


def calc_Tw_LW(Re, L, P, Tf, χ, qpp, Tw_guess):
    Prl = satPropP('PRANDTL', P, 0)
    ρl, ρv = fgSatPropP('D', P)

    F = (1 + χ*Prl*(ρl/ρv - 1))**0.35
    S = 1/(1 + 0.055*(F**0.1)*(Re**0.16))
    # print(f"S: {S}")

    Tsat = PropsSI('T', 'P', P, 'Q', 0, WATER)
    hL = calc_h_DB(Re, L, P, Tf)
    pr = P / P_CRIT_WATER

    hPool = 55 * (pr**0.12) * (qpp**(2/3)) * ((-np.log10(pr))**(-0.55)) * (M_WATER**(-0.5))

    dbprint(f"pr: {pr}, ")
    dbprint(f"Tf: {Tf} P: {P} q'': {qpp} W/m²")
    dbprint(f"hL: {hL} hPool: {hPool}")
    dbprint(f"F: {F} S: {S}")

    fudge = 0.1 #K
    if (χ > 0):
        dbprint(f"2 phase flow")
        Tw = _calc_Tw_LW_2PF(F, hL, S, hPool, Tsat, qpp)
    else:
        dbprint(f"1 phase flow")
        zero_func = lambda Tw: np.sqrt((F*hL*(Tw-Tf))**2 + (S*hPool*(Tw-Tsat))**2) - qpp
        Tw = newton(zero_func, Tw_guess, maxiter=150)
        # Tw = _calc_Tw_LW_1PF(F, hL, S, hPool, Tsat, Tf, qpp, Tw_guess)


    dbprint(f" -> Tw: {Tw} K")
    return Tw

def _calc_Tw_LW_2PF(F, hL, S, hPool, Tsat, qpp):
    hEff = ((F*hL)**2 + (S*hPool)**2)**0.5
    return Tsat + qpp / hEff

def _calc_Tw_LW_1PF(F, hL, S, hPool, Tsat, Tf, qpp, Tw_guess):
    zero_func = lambda Tw: np.sqrt((F*hL*(Tw-Tf))**2 + (S*hPool*(Tw-Tsat))**2) - qpp
    Tw = newton(zero_func, Tw_guess, maxiter=150)
    return Tw

hf, hg = fgSatPropP('H', Pa_1ATM)
hfg = hg - hf

ΔTs0 = -85
T_INIT = T_SAT + ΔTs0

χe0 = ΔTs0*cp / hfg


## Geometric parameters
D = 0.01 # m
qpp = 500_000 # W / m²
G = 1000 # kg / m²s
Perim = PI*D
Af = PI*(D**2)*0.25 # derived: m²?

z0 = -cp*Af*G*ΔTs0 / (Perim*qpp)
z1 = z0 + Af*G*hfg / (Perim*qpp)
print(f"Reaching saturation at {z0} meters, vapor at {z1} meters")

n = 500
# dz = z1 / n
# z_range = np.linspace(0, z1, n)
z_range = z1*(np.linspace(0,1,n)**2)

Tf = np.zeros(n)
Tw = np.zeros(n)

dχedz = Perim*qpp / (Af*G*hfg)

ONE_PHASE = 1
TWO_PHASE = 2
ht_mode = ONE_PHASE
for i in range(n):
    z = z_range[i]
    χe = χe0 + dχedz*z

    Tf[i] = T_SAT+(χe*hfg/cp) if (χe < 0) else T_SAT

    Re = calc_Re(D, G, mu)
    print(f"Re: {Re}")
    if ht_mode == ONE_PHASE:
        h = calc_h_DB(Re, D, Pa_1ATM, Tf[i])
        # print(f"Target Tw: {type(Tw)}")
        # print(f"Tfi: {type(Tf)}, then h = {h} W/m²K")
        Tw[i] = Tf[i] + qpp / h
        print(f"Tw: {Tw[i]}")
    elif ht_mode == TWO_PHASE:
        χ = 0 if χe < 0 else χe
        Tw[i] = calc_Tw_LW(Re, D, Pa_1ATM, Tf[i], χ, qpp, Tw[i-1])
    else:
        raise ValueError(f"{ht_mode} is not a valid heat transfer mode")

    fudge = 0.0
    if Tw[i] > T_SAT+fudge:
        ht_mode = TWO_PHASE
    else:
        ht_mode = ONE_PHASE

plt.plot(z_range, Tf-K(0), label="Fluid T")
plt.plot(z_range, Tw-K(0), label='Wall T')
plt.xlabel("Z (m)")
plt.ylabel("T (⁰C)")
plt.legend()
plt.show()
