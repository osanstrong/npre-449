# Input (optional)
import sys
args = sys.argv

# Solving
import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.optimize import newton, root

# Post-processing/plotting
from matplotlib import pyplot as plt

#### ---- User Configuration ---- ####
PWR = 1
BWR = 2
option = PWR # 1 for PWR, 2 for BWR
if (len(args) > 1):
    if args[1] in ['1', 'PWR']:
        option = PWR
    elif args[2] in ['2', 'BWR']:
        option = BWR
#### -END User Configuration ---- ####


## Debugging
PRINT_DEBUG = True
def dbprint(str):
    if PRINT_DEBUG:
        print(str)

## Fundamental Constants
PI = 3.14159265358979323
WATER = 'IF97::Water'
P_CRIT_WATER = 22.064 * 1e6 # MPa -> Pa
M_WATER = 18.05 # g / mol
K = lambda deg_C: deg_C + 273.15
g = 9.81 # m / s2


## Shared setup
q_lin = lambda q0_lin, H, z: q0_lin*np.sin(PI*(z/H))

def calc_Re(D, G, mu):
    Re = G*D / mu
    return Re

def calc_f_1ph(Re):
    return 0.316*(Re**-0.25)

def calc_dP(G, drrhodz, f, A, Pwet, rho, g):
    # Assuming f is a Darcy friction factor, which is 4 times higher than a fanning friction factor
    return -((G**2)*drrhodz + 0.5*f*(G**2)*Pwet/(rho*A)/4 + rho*g)
    # return -(0 + rho*g)

def calc_dchiedz(hfg, qlin, Af, G, dhfdP, chie, dhfgdP, dPdz):
    return (qlin/(Af*G) - ((dhfdP + chie*dhfgdP)*dPdz)) / hfg 

def propPT(key, P, T):
    return PropsSI(key, 'P', P, 'T', T, WATER)

def fgSatPropP(key, P):
    fProp = PropsSI(key, 'P', P, 'Q', 0, WATER)
    gProp = PropsSI(key, 'P', P, 'Q', 1, WATER)
    return fProp, gProp

def satPropP(key, P, chi):
    fP, gP = fgSatPropP(key, P)
    return chi*gP + (1-chi)*fP

'''
Separate because there doesn't seem to be a dedicated key for specific volume
'''
def satrrhoP(P, chi):
    frho, grho = fgSatPropP('D', P)
    return ((1-chi)/frho + chi/grho)

def calc_Tf(chie, P, cp):

    hf = PropsSI('H', 'P', P, 'Q', 0, WATER)
    hg = PropsSI('H', 'P', P, 'Q', 1, WATER)
    Tsat = PropsSI('T', 'P', P, 'Q', 0, WATER)

    cpf = PropsSI('CPMASS', 'P', P, 'Q', 0, WATER)
    cpg = PropsSI('CPMASS', 'P', P, 'Q', 1, WATER)
    hfg = hg - hf

    if chie <=0:
        Tf = chie*hfg/cp + Tsat
    elif chie >= 1:
        Tf = (chie-1)*hfg/cpg + Tsat
    else:
        Tf = Tsat
    return Tf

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
def calc_h_DB(Re, L, P, T, sat=False):
    Pr = propPT('PRANDTL', P, T) if not sat else PropsSI('PRANDTL', 'P', P, 'Q', 0, WATER)
    Nu = calc_Nu_DB(Re, Pr)
    k = propPT('CONDUCTIVITY', P, T) if not sat else PropsSI('CONDUCTIVITY', 'P', P, 'Q', 0, WATER)
    # Nu = hL/k
    # -> h = Nu k / L
    return Nu*k / L


def calc_Tw_LW(Re, L, P, Tf, chi, qpp, Tw_guess):
    Prl = satPropP('PRANDTL', P, 0)
    rhol, rhov = fgSatPropP('D', P)

    F = (1 + chi*Prl*(rhol/rhov - 1))**0.35
    S = 1/(1 + 0.055*(F**0.1)*(Re**0.16))
    # print(f"S: {S}")

    Tsat = PropsSI('T', 'P', P, 'Q', 0, WATER)
    sat_fudge = 0.1 #When within 0.1 degrees C of sat, use sat lq prop
    hL = calc_h_DB(Re, L, P, Tf, sat = abs(Tf-Tsat) < sat_fudge)
    pr = P / P_CRIT_WATER

    hPool = 55 * (pr**0.12) * (qpp**(2/3)) * ((-np.log10(pr))**(-0.55)) * (M_WATER**(-0.5))

    dbprint(f"pr: {pr}, ")
    dbprint(f"Tf: {Tf} P: {P} q'': {qpp} W/m2")
    dbprint(f"hL: {hL} hPool: {hPool}")
    dbprint(f"F: {F} S: {S}")

    fudge = 0.1 #K
    # if (Tw_guess > (Tsat - fudge)):
    chi_fudge = 0.01 # Unitless, just want to see if this works
    if chi > 0: 
        Tw = _calc_Tw_LW_2PF(F, hL, S, hPool, Tsat, qpp)
    else:
        zero_func = lambda Tw: np.sqrt((F*hL*(Tw-Tf))**2 + (S*hPool*(Tw-Tsat))**2) - qpp
        Tw, res = newton(zero_func, Tw_guess, maxiter=150, full_output=True, disp=False)
        if not res.converged:
            Tw = _calc_Tw_LW_2PF(F, hL, S, hPool, Tsat, qpp)
            dbprint(f'Failed to converge at Tf: {Tf} to Tsat: {Tsat}')
        # Tw = root(zero_func, Tw_guess)


    dbprint(f" -> Tw: {Tw} K")
    return Tw

def _calc_Tw_LW_2PF(F, hL, S, hPool, Tsat, qpp):
    hEff = ((F*hL)**2 + (S*hPool)**2)**0.5
    return Tsat + qpp / hEff

'''
Eq. 10.6, critical heat flux
'''
def calc_qppmax(P):
    rhof, rhog = fgSatPropP('D', P)
    hf, hg = fgSatPropP('H', P)
    hfg = hg - hf
    g = 9.81 # m / s2
    sigma = satPropP('SURFACE_TENSION', P, 0) # N / m

    C_ZUBER = PI / 24

    return C_ZUBER*hfg*rhof* ((sigma*g*(rhof-rhog)/(rhog**2))**0.25)


class Config:
    def prop00(self, name):
        return propPT(name, self.P0, self.Tf0)
    
    def __init__(self, rtype):
        self.rtype = rtype

        ## Material parameters (conductivity) seem to be the same
        self.kgap = 0.25 # W/mK
        self.kfuel = 3.6 # W/mK
        self.kclad = 21.5 # W/mK

        if rtype == PWR:
            # PWR params

            ## Givens for PWR
            self.H = 4.1 #m
            self.Drod = 0.94 / 100 # m, originally cm
            self.Pitch = 1.25 / 100 # m, originally cm
            self.Dfuel = 0.81 / 100 # ''
            self.tgap = 0.005 / 100 # ''

            ## Inlet conditions
            self.G = 3800 # kg / m2s
            self.qp0 = 380 * 100 # W / m, originally W/cm
            self.P0 = 15 * 1e6 # Pa, originally MPa
            self.Tf0 = K(277) # K, orignally degC


            


            pass
        elif rtype == BWR:
            # BWR params

            ## Geometry
            self.H = 4.0 # m
            self.Drod = 1.228 / 100 # m, originally cm
            self.Pitch = 1.621 / 100 # ''
            self.Dfuel = 1.041 / 100 # ''
            self.tgap = 0.011 / 100 # ''
            

            ## Inlet conditions
            self.P0 = 7.5 * 1e6
            self.G = 2350 # kg / m2s
            self.qp0 = 550 * 100 # W / m, orginally /cm
            self.Tf0 = K(272)
        else:
            raise ValueError(f"Type {rtype} does not correspond to either PWR ({PWR}) or BWR ({BWR})")
        self.recalc_secondaries()

    def recalc_secondaries(self):
        self.Dgap = self.Dfuel + 2*self.tgap # '', diameter to where gap meets cladding

        self.Af = self.Pitch**2 - (0.25 * PI * self.Drod**2)
        self.Pwet = PI*self.Drod
        self.Pheat = self.Pwet
        self.Lchar = self.Drod
        self.Lchar = 4 * self.Af / self.Pwet
        dbprint(f"Pwet and Pheat: {self.Pwet} m")
        dbprint(f"Fluid area Af: {self.Af} m2")
        dbprint(f"Characteristic length: {self.Lchar} m")

        ## Properties constant 
        self.mu = self.prop00('viscosity')
        self.cp = self.prop00('CPMASS')
        self.rho = self.prop00('D')
        dbprint(f"Dynamic viscosity: {self.mu} Pa s")


        self.Re = calc_Re(self.Lchar, self.G, self.mu)
        dbprint(f"Reynolds number: {self.Re} >> 10,000 -> Turbulent flow")
        dbprint(f"Which leads to friction factor f = {calc_f_1ph(self.Re)}")
        pass
        

def solve_distributions(c, n):



    dz = c.H / n

    z = np.linspace(0, c.H, n)
    hfhg = lambda P: (
                PropsSI('H', 'P', P, 'Q', 0, WATER),
                PropsSI('H', 'P', P, 'Q', 1, WATER))

    ## P
    P = np.zeros(n)
    P[0] = c.P0
    f = calc_f_1ph(c.Re)    
    Tf = np.zeros(n)
    Tf[0] = c.Tf0
    chie = np.zeros(n)
    hf0, hg0 = hfhg(c.P0)
    hfg0 = hg0-hf0
    Tsat0 = PropsSI('T', 'P', c.P0, 'Q', 0.5, WATER)
    chie[0] = c.cp*(c.Tf0-Tsat0)/hfg0

    rrho = np.zeros(n)
    rrho[0] = c.rho


    dbprint(f"Tf at inlet: {c.Tf0} K")
    dbprint(f"Tsat at inlet: {Tsat0} K")
    dbprint(f"cp at inlet: {c.cp} J/kgK")
    dbprint(f'h_fg at inlet: {hfg0} J/kg')
    dbprint(f"chie0: {chie[0]}")


    for i in range(n-1):
        # TODO: Add the drrho/dz to this input for BWR / when fluid enters two-phase flow / chi > 0
        # TODO: Put rho as a function of chi for when chi>0

        drrhodz = 0
        rrho[i] = 1/c.rho
        if (chie[i-1] > 0):
            # rrho[i] = satPropP("VOLUME", P[i], chie[i-1])
            rrho[i] = satrrhoP(P[i], chie[i-1])
            drrhodz = (rrho[i] - rrho[i-1]) / (z[i]-z[i-1])

        dPdz = calc_dP(c.G, drrhodz, f, c.Af, c.Pwet, 1/rrho[i], g)
        dP = dPdz * dz
        P[i+1] = P[i] + dP

        # Properties
        
        
        hfi, hgi = hfhg(P[i])
        hfgi = hgi - hfi

        hfn, hgn = hfhg(P[i])
        hfgn = hgn - hfn

        dhfdP = (hfn-hfi) / dP
        dhfgdP = (hfgn-hfgi) / dP

        qp = q_lin(c.qp0, c.H, z[i])
        qpp = qp / c.Pheat
        dbprint(f"q': {qp} W/m -> q'': {qpp}")
        dchiedz = calc_dchiedz(hfgi, qp, c.Af, c.G, dhfdP, chie[i], dhfgdP, dPdz)
        chie[i+1] = chie[i] + dchiedz*dz
        Tf[i+1] = calc_Tf(chie[i+1], P[i+1], c.cp)

    ## Secondary temperature evaluations

    Tw = np.zeros(n)
    # Tw[0]
    Tgap = np.zeros(n) # At edge of gap and inner of clad
    Tfuel = np.zeros(n) # At outer of fuel and inner of gap
    Tcl = np.zeros(n) # At center of fuel
    Tsat = np.zeros(n)

    # hf = np.zeros(n) # heat transfer 

    ONE_PHASE = 1
    TWO_PHASE = 2
    ht_status = ONE_PHASE    
    for i in range(n):
        qp = q_lin(c.qp0, c.H, z[i])
        Tsat[i] = PropsSI('T', 'P', P[i], 'Q', 0, WATER)

        qpp = qp / c.Pheat
        ## Heat transfer, then 
        if ht_status == ONE_PHASE:
            h = calc_h_DB(c.Re, c.Lchar, P[i], Tf[i])
            # hf[i] = h
            Tw[i] = Tf[i] + qpp / h
            if (Tw[i] >= Tsat[i]):
                dbprint(f"h right before LW: {h} W/m2K")
        elif ht_status == TWO_PHASE:
            Tw[i] = calc_Tw_LW(c.Re, c.Lchar, P[i], Tf[i], 0, qpp, Tw[i-1]) # Calls previous Tw as a starting guess, but this is never called on z=0
        if Tw[i] >= Tsat[i]:
            ht_status = TWO_PHASE
        elif Tw[i] < Tsat[i]:
            ht_status = ONE_PHASE
        ## within clad
        # Tin = Tout + q'/2kpi * ln(Rout/Rin) for annulars
        Rc = c.Drod / 2
        Rf = c.Dfuel / 2
        Rg = Rf + c.tgap

        Tgap[i] = Tw[i] + (qp / (2*c.kclad*PI)) * np.log(Rc / Rg)
        ## Edge of fuel
        Tfuel[i] = Tgap[i] + (qp / (2*c.kgap*PI)) * np.log(Rg / Rf)



        #Within fuel
        qppp = qp / (PI * (Rf**2))
        Tcl[i] = Tfuel[i] + ((Rf**2)*qppp/(4*c.kfuel))


    ## Sanity check
    qtot_an = c.qp0*2*c.H/PI
    # qtot_nu = sum(q_lin(qp0, H, z))*dz
    # print(f"Qtot analytic: {qtot_an} W")
    # print(f"Qtot numeric:  {qtot_nu} W")
    m = c.G*c.Af
    hin = propPT('H', c.P0, c.Tf0)  
    hout = hin + qtot_an
    dbprint(f"h goes from\n{hin} J/kg to\n{hout} J/kg")
    # Tfout = PropsSI('T', 'P', P[-1], 'H', hout)
    Tfout = c.Tf0 + qtot_an/(m*c.cp)
    dbprint(f"Which translates to (analytic) final Tf of {Tfout-K(0)}degC")


    return z, Tf, Tw, Tgap, Tfuel, Tcl, Tsat, chie, P


## Variation

if option == PWR:
    base_config = Config(PWR)


    n = 500
    dz = base_config.H / n

    ## Main solve
    #0, 1,  2,    3,     4,   5,    6,  7, 8
    z, Tf, Tw, Tgap, Tfuel, Tcl, Tsat, chie, P = solve_distributions(base_config, n)

    qpp_max = calc_qppmax(base_config.P0)
    qpp = q_lin(base_config.qp0, base_config.H, z) / base_config.Pheat

    BWR_qpp_max = calc_qppmax(7.5*1e6)

    IDX_TCL = 5
    IDX_chiE = 7
    IDX_Z = 0
    IDX_Tf = 1
    IDX_Tw = 2



    ## A1: Mesh convergence
    n_sweep = [5, 16, 50, 160, 500]
    # n_sweep = [16, 50, 160, 500]
    n_results = [solve_distributions(base_config, ni) for ni in n_sweep]

    # for i, ni in enumerate(n_sweep):
    #     res = n_results[i]
    #     zi = res[IDX_Z]
    #     Tfi = res[IDX_Tf]
    #     Twi = res[IDX_Tw]

    #     plt.plot(Tfi-K(0), zi, label=f'n = {ni}')
    # plt.xlabel("Tf (degC)")
    # plt.ylabel("z (m)")
    # plt.legend()
    # plt.show()
    

    ## Parameter sweeps
    def plot_chie_Tcl(params, param_label, results):
        fig, ax1 = plt.subplots()

        color = 'tab:red'
        ax1.set_xlabel(param_label)
        ax1.set_ylabel('chie at outlet (-)', color=color)

        
        ax1.scatter(params, [res[IDX_chiE][-1] for res in results], color=color)
        ax1.tick_params(axis='y', labelcolor=color)

        ax2 = ax1.twinx()  # instantiate a second Axes that shares the same x-axis

        color = 'tab:blue'
        ax2.set_ylabel('Peak $T_{cl}$ (degC)', color=color)  # we already handled the x-label with ax1
        ax2.scatter(params, [max(res[IDX_TCL]) - K(0) for res in results], color=color)
        ax2.tick_params(axis='y', labelcolor=color)

        fig.tight_layout()  # otherwise the right y-label is slightly clipped
        plt.show()
        return fig, ax1, ax2

    def conf_custom(name, val):
        conf = Config(PWR)
        conf.__setattr__(name, val)
        conf.recalc_secondaries()
        return conf


    # P0_sweep = [P_MPa*1e6 for P_MPa in [14, 14.5, 15, 15.5, 16, 16.5, 17, 17.5, 18]]
    # dT_sweep = [-50, -35, -25, -15, -5, 0, 5, 15, 25, 35, 50]
    # dT_sweep = [-50, -35, -25, -15, -5, 0, 5]
    # Tf0_sweep = [base_config.Tf0 + dT for dT in dT_sweep]
    # clad_sweep = [base_config.Drod * mod for mod in [0.95, 0.96, 0.97, 0.98, 0.99, 1, 1.01, 1.02, 1.03, 1.04, 1.05]]

    # G_sweep = [base_config.G * mod for mod in [0.9, 0.91, 0.93, 0.95, 1, 1.1, 1.2, 1.3, 1.5, 2]]

    # H_sweep = [base_config.H*mod for mod in [0.4, 0.6, 0.7, 0.8, 0.9, 0.95, 1, 1.05, 1.0]]
    # Pitch_sweep = [base_config.Pitch*mod for mod in [0.98, 1, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5]]#, 1.6, 1.7, 1.8, 2.0, 2.2, 2.4, 3.0]]
    
    # P0_results = [solve_distributions(conf_custom('P0', P0), n) for P0 in P0_sweep]
    # plot_chie_Tcl([P0/1e6 for P0 in P0_sweep], 'Inlet P (MPa)', P0_results)

    # Tf0_results = [solve_distributions(conf_custom('Tf0', Tf0), n) for Tf0 in Tf0_sweep]
    # plot_chie_Tcl([Tf0-K(0) for Tf0 in Tf0_sweep], 'Inlet Tf (degC)', Tf0_results)

    # Drod_results = [solve_distributions(conf_custom('Drod', Drod), n) for Drod in clad_sweep]
    # plot_chie_Tcl([(Drod - base_config.Dgap) * 100 / 2 for Drod in clad_sweep], 'Clad thickness (cm)', Drod_results)

    # G_results = [solve_distributions(conf_custom('G', G), n) for G in G_sweep]
    # plot_chie_Tcl(G_sweep, 'G (kg/m2s)', G_results)

    # H_results = [solve_distributions(conf_custom('H', H), n) for H in H_sweep]
    # plot_chie_Tcl(H_sweep, 'H (m)', H_results)

    # Pitch_results = [solve_distributions(conf_custom('Pitch', Pitch), n) for Pitch in Pitch_sweep]
    # plot_chie_Tcl([Pitch*100 for Pitch in Pitch_sweep], 'Pitch (cm)', Pitch_results)






    # plt.plot(Tf-K(0), z*100, label="Fluid T from chie")
    # plt.plot(Tw-K(0), z*100, label="Outer wall T")
    # plt.plot(Tgap-K(0), z*100, label="Inside clad T")
    # plt.plot(Tfuel-K(0), z*100, label="Outside fuel T")
    # plt.plot(Tcl-K(0), z*100, label="Fuel Centerline T")

    # plt.plot(Tsat-K(0), z*100, linestyle='--', label="T$_{sat}$")
    # plt.xlabel("T (degC)")
    # plt.ylabel("z (cm)")
    # plt.legend()
    # plt.show()

    # print(f"chie: {chie}")
    # plt.plot(chie, z*100, label="Equilibrium quality chie")
    # plt.xlabel("chie")
    # plt.ylabel("z (cm)")
    # plt.legend()
    # plt.show()


    # plt.plot(P, z*100, label="Pressure")
    # plt.xlabel("P (Pa)")
    # plt.ylabel("z (cm)")
    # plt.legend()
    # plt.show()

    dbprint(f"critical heat flux: {qpp_max} W/m2")
    dbprint(f"vs {BWR_qpp_max} W/m2 if P is halved")
    plt.plot(qpp, z*100 )
    plt.xlabel("DNBR (-)")
    plt.ylabel("z (cm)")
    plt.show()

    # plt.plot(hf, z*100, label="h (W/m2K)")
    # plt.xlabel("h (W/m2K)")
    # plt.ylabel("z (cm)")
    # plt.legend()
    # plt.show()
    
    pass
elif option == BWR:
    base_config = Config(BWR)

    n = 500
    dz = base_config.H / n

    ## Main solve
    #0, 1,  2,    3,     4,   5,    6,  7, 8
    z, Tf, Tw, Tgap, Tfuel, Tcl, Tsat, chie, P = solve_distributions(base_config, n)
    IDX_TCL = 5
    IDX_chiE = 7


    plt.plot(Tf-K(0), z*100, label="Fluid T from chie")
    # plt.plot(Tfd-K(0), z*100, linestyle='--', label="Fuid T (alternate calculation)")
    plt.plot(Tw-K(0), z*100, label="Outer wall T")
    plt.plot(Tgap-K(0), z*100, label="Inside clad T")
    plt.plot(Tfuel-K(0), z*100, label="Outside fuel T")
    plt.plot(Tcl-K(0), z*100, label="Fuel Centerline T")

    plt.plot(Tsat-K(0), z*100, linestyle='--', label="T$_{sat}$")
    plt.xlabel("T (degC)")
    plt.ylabel("z (cm)")
    plt.legend()
    plt.show()

    print(f"chie: {chie}")
    plt.plot(chie, z*100, label="Equilibrium quality chie")
    plt.xlabel("chie")
    plt.ylabel("z (cm)")
    plt.legend()
    plt.show()


    plt.plot(P, z*100, label="Pressure")
    plt.xlabel("P (Pa)")
    plt.ylabel("z (cm)")
    plt.legend()
    plt.show()
    pass
else:
    raise ValueError(f"'{option}' is not a valid case option (1 for PWR, 2 for BWR)")