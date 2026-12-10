

# Solving
import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.optimize import newton, root


## Debugging
PRINT_DEBUG = True
def dbprint(str):
    if PRINT_DEBUG:
        print(str)

## Reactor types
PWR = 1
BWR = 2


## Fundamental Constants
PI = 3.14159265358979323
WATER = 'IF97::Water'
P_CRIT_WATER = 22.064 * 1e6 # MPa -> Pa
M_WATER = 18.05 # g / mol
K = lambda deg_C: deg_C + 273.15
g = 9.81 # m / s²


## Shared setup
q_lin = lambda q0_lin, H, z: q0_lin*np.sin(PI*(z/H))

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
    return PropsSI(key, 'P', P, 'T', T, WATER)

def fgSatPropP(key, P):
    fProp = PropsSI(key, 'P', P, 'Q', 0, WATER)
    gProp = PropsSI(key, 'P', P, 'Q', 1, WATER)
    return fProp, gProp

def satPropP(key, P, χ):
    fP, gP = fgSatPropP(key, P)
    return χ*gP + (1-χ)*fP

'''
Separate because there doesn't seem to be a dedicated key for specific volume
'''
def satrρP(P, χ):
    fρ, gρ = fgSatPropP('D', P)
    return ((1-χ)/fρ + χ/gρ)

def calc_Tf(χe, P, cp):

    hf = PropsSI('H', 'P', P, 'Q', 0, WATER)
    hg = PropsSI('H', 'P', P, 'Q', 1, WATER)
    Tsat = PropsSI('T', 'P', P, 'Q', 0, WATER)

    cpf = PropsSI('CPMASS', 'P', P, 'Q', 0, WATER)
    cpg = PropsSI('CPMASS', 'P', P, 'Q', 1, WATER)
    hfg = hg - hf

    if χe <=0:
        Tf = χe*hfg/cp + Tsat
    elif χe >= 1:
        Tf = (χe-1)*hfg/cpg + Tsat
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


def calc_Tw_LW(Re, L, P, Tf, χ, qpp, Tw_guess):
    Prl = satPropP('PRANDTL', P, 0)
    ρl, ρv = fgSatPropP('D', P)

    F = (1 + χ*Prl*(ρl/ρv - 1))**0.35
    S = 1/(1 + 0.055*(F**0.1)*(Re**0.16))
    # print(f"S: {S}")

    Tsat = PropsSI('T', 'P', P, 'Q', 0, WATER)
    sat_fudge = 0.1 #When within 0.1 degrees C of sat, use sat lq prop
    hL = calc_h_DB(Re, L, P, Tf, sat = abs(Tf-Tsat) < sat_fudge)
    pr = P / P_CRIT_WATER

    hPool = 55 * (pr**0.12) * (qpp**(2/3)) * ((-np.log10(pr))**(-0.55)) * (M_WATER**(-0.5))

    dbprint(f"pr: {pr}, ")
    dbprint(f"Tf: {Tf} P: {P} q'': {qpp} W/m²")
    dbprint(f"hL: {hL} hPool: {hPool}")
    dbprint(f"F: {F} S: {S}")

    fudge = 0.1 #K
    # if (Tw_guess > (Tsat - fudge)):
    χ_fudge = 0.01 # Unitless, just want to see if this works
    if χ > 0: 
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
    ρf, ρg = fgSatPropP('D', P)
    hf, hg = fgSatPropP('H', P)
    hfg = hg - hf
    g = 9.81 # m / s²
    σ = satPropP('SURFACE_TENSION', P, 0) # N / m

    C_ZUBER = PI / 24

    return C_ZUBER*hfg*ρf* ((σ*g*(ρf-ρg)/(ρg**2))**0.25)

'''
Taken from TK 12-62
P in Pa, converting to formula in MPa
Dh = heated dameter (so I assume pheat / PI)
G = Mass flux (kg/m²s)
h in J/kg as per coolprop, to then be converted to kJ/kg
 - hin: inlet enthalpy
 - hf: saturated lquid enthalpy

formula written in kW/m², so converted back to W/m²
'''
def calc_CHF_unform(P_Pa, G, hf, hin, Dh, χe):
    P_Mpa = P_Pa / 1e6
    hf_kJkg = hf / 1000
    hin_kJkg = hin / 1000

    dbprint(f"Types: {[type(o) for o in [P_Mpa, hf, hin, G, Dh, χe]]}")

    qpp_cr_kJm2 = (
        (2.022 - 0.06238*P_Mpa) + 
        (0.1722 - 0.01427*P_Mpa)*np.exp(
            (18.177 - 0.5987*P_Mpa)*χe
        )) * (
            (0.1484 - 1.596*χe + 0.1729*χe*abs(χe))*2.326*G + 3271
        ) * (
            1.157 - 0.869*χe
        ) * (
            0.2664 + 0.8357*np.exp(-124.1 * Dh)
        ) * (
            0.8258 + 0.0003413*(hf_kJkg-hin_kJkg)
        )
    qpp_cr_Jm2 = qpp_cr_kJm2 * 1000
    return qpp_cr_Jm2

'''
G in kg / m²s
χe at l / at distance to DNB as predicted by uniform q''cr model

returns C in 1/m
Eq. 12-63
'''
def calc_C(G, χe_l):
    return (4.23e6 * ((1 - χe_l)**7.9)) / ((G)**1.72)

'''
z_idx: idx of l term in 12-60
'''
def calc_F(C, qpp, z_idx, z):
    denom = qpp[z_idx] * (1-np.exp(-C * z[z_idx]))
    numer = C * np.trapezoid(qpp[:z_idx+1]*np.exp(-C*(z[z_idx] - z[:z_idx+1])), x=z[:z_idx+1])
    # dbprint(f"denom: {denom} vs numer: {numer}")
    F = numer / denom
    return F

'''
Uses W3 correlation, however, ensure units:
P: Pa
h: W/m²
'''
def calc_CHF_W3(P, G, hf, hin, Dh, χe, qpp, z, z_idx):
    u_chf = calc_CHF_unform(P, G, hf, hin, Dh, χe)
    C = calc_C(G, χe)
    F = calc_F(C, qpp, z_idx, z)
    # dbprint(f"Factors: {u_chf}, {F}, {C}")
    chf = u_chf / F
    return chf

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
            self.G = 3800 # kg / m²s
            self.qp0 = 380 * 100 # W / m, originally W/cm
            self.P0 = 15 * 1e6 # Pa, originally MPa
            self.Tf0 = K(277) # K, orignally ⁰C


            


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
            self.G = 2350 # kg / m²s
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
        dbprint(f"Fluid area Af: {self.Af} m²")
        dbprint(f"Characteristic length: {self.Lchar} m")

        ## Properties constant 
        self.μ = self.prop00('viscosity')
        self.cp = self.prop00('CPMASS')
        self.ρ = self.prop00('D')
        dbprint(f"Dynamic viscosity: {self.μ} Pa s")


        self.Re = calc_Re(self.Lchar, self.G, self.μ)
        dbprint(f"Reynolds number: {self.Re} >> 10,000 -> Turbulent flow")
        dbprint(f"Which leads to friction factor f = {calc_f_1ph(self.Re)}")
        
        
        self.Rc = self.Drod / 2
        self.Rf = self.Dfuel / 2
        self.Rg = self.Rf + self.tgap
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
    χe = np.zeros(n)
    hf0, hg0 = hfhg(c.P0)
    hfg0 = hg0-hf0
    Tsat0 = PropsSI('T', 'P', c.P0, 'Q', 0.5, WATER)
    χe[0] = c.cp*(c.Tf0-Tsat0)/hfg0

    rρ = np.zeros(n)
    rρ[0] = c.ρ


    dbprint(f"Tf at inlet: {c.Tf0} K")
    dbprint(f"Tsat at inlet: {Tsat0} K")
    dbprint(f"cp at inlet: {c.cp} J/kgK")
    dbprint(f'h_fg at inlet: {hfg0} J/kg')
    dbprint(f"χe0: {χe[0]}")


    for i in range(n-1):
        # TODO: Add the drρ/dz to this input for BWR / when fluid enters two-phase flow / χ > 0
        # TODO: Put ρ as a function of χ for when χ>0

        drρdz = 0
        rρ[i] = 1/c.ρ
        if (χe[i-1] > 0):
            # rρ[i] = satPropP("VOLUME", P[i], χe[i-1])
            rρ[i] = satrρP(P[i], χe[i-1])
            drρdz = (rρ[i] - rρ[i-1]) / (z[i]-z[i-1])

        dPdz = calc_dP(c.G, drρdz, f, c.Af, c.Pwet, 1/rρ[i], g)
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
        dχedz = calc_dχedz(hfgi, qp, c.Af, c.G, dhfdP, χe[i], dhfgdP, dPdz)
        χe[i+1] = χe[i] + dχedz*dz
        Tf[i+1] = calc_Tf(χe[i+1], P[i+1], c.cp)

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
                dbprint(f"h right before LW: {h} W/m²K")
        elif ht_status == TWO_PHASE:
            Tw[i] = calc_Tw_LW(c.Re, c.Lchar, P[i], Tf[i], 0, qpp, Tw[i-1]) # Calls previous Tw as a starting guess, but this is never called on z=0
        if Tw[i] >= Tsat[i]:
            ht_status = TWO_PHASE
        elif Tw[i] < Tsat[i]:
            ht_status = ONE_PHASE
        ## within clad
        # Tin = Tout + q'/2kπ * ln(Rout/Rin) for annulars
        Rc = c.Rc
        Rf = c.Rf
        Rg = c.Rg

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
    dbprint(f"Which translates to (analytic) final Tf of {Tfout-K(0)}⁰C")

    if c.rtype == PWR:
        DNBR = calc_PWR_DNBR(P, c, χe, z, n)
    elif c.rtype == BWR:
        χ = np.maximum(χe, np.zeros(n))
        DNBR = calc_BWR_DNBR(c, P, χ, z)

    return z, Tf, Tw, Tgap, Tfuel, Tcl, Tsat, χe, P, DNBR

def calc_radial_Ts(c, z, Tw):
    qp = q_lin(c.qp0, c.H, z)
    
    r_clad = np.linspace(c.Rc, c.Rg, 100)
    T_clad = Tw + (qp / (2*c.kclad*PI)) * np.log(c.Rc / r_clad)

    T_fe = T_clad[0] + (qp / (2*c.kgap*PI)) * np.log(c.Rg / c.Rf)

    r_fuel = np.linspace(c.Rf, 0, 100)
    qppp = qp / (PI * (c.Rf**2))
    T_fuel = T_fe + ((c.Rf**2 - r_fuel**2)*qppp/(4*c.kfuel))
    return r_clad, T_clad, r_fuel, T_fuel


def calc_PWR_DNBR(P, conf, χe, z, n):
    hf = satPropP('H', P[0], 0)
    hin = propPT('H', P[0], conf.Tf0)
    # print(f"h types: {[type(h) for h in [hf, hin]]}")
    # dbprint(f"hf: {hf}, hin: {hin}")
    # chf_uniform = calc_CHF_unform(P, conf.G, hf, hin, conf.Pheat/PI, χe)

    H_ext = conf.H * 0.05
    qpp_ext = q_lin(conf.qp0, conf.H + H_ext, z+0.5*H_ext)/conf.Pheat
    chf = np.array([
        calc_CHF_W3(P[i], conf.G, hf, hin, conf.Pheat/PI, χe[i], 
                    qpp_ext, 
                    z, i) for i in range(n)
    ])
    DNBR = chf / qpp_ext
    return DNBR

'''
Returns in W / m²
12.71, a and b
'''
def calc_CHF_biasi(D, G, P, χ):
    P_MPa = P / 1e6
    P_bar = 10*P_MPa
    n = 0.4 if D >= 0.01 else 0.6

    F = lambda pbar: 0.7249 + 0.099*pbar*np.exp(-0.032*pbar)
    H = lambda pbar: -1.159 + 0.149*pbar*np.exp(-0.019*pbar) + 9*pbar/(10+pbar**2)
    qpp_a = 2.764e7 * ((100*D)**-n) * (G**-(1/6)) * (1.468*F(P_bar)*(G**(-1/6))-χ)
    qpp_b = 15.048e7* ((100*D)**-n) * (G**-0.6) * H(P_bar)*(1-χ)

    return np.maximum(qpp_a, qpp_b)

def calc_BWR_DNBR(conf, P, χ, z):
    D = 4* conf.Af / conf.Pwet
    chf = calc_CHF_biasi(D, conf.G, P, χ)
    H_ext = conf.H * 0.05
    qpp_ext = q_lin(conf.qp0, conf.H + H_ext, z+0.5*H_ext) / conf.Pheat

    return chf / qpp_ext

'''
Assumes all rods are fuel, such that Dh=De = D
G = mass flux in kg/m²s
P = local pressure in Pa
D = hydraulic diameter in m
'''
def calc_χc_CISE4(L_cr, P, G, D):
    Gstar = 3375*((1-P/P_CRIT_WATER)**3)
    a = 1/(1 + 1.481e-4*((1-P/P_CRIT_WATER)**-3)*G) if G < Gstar else (1-P/P_CRIT_WATER)/((G/1000)**(1/3))
    b = 0.199 * ((P_CRIT_WATER/P - 1)**0.4) * G * (D**1.4)

    χc = a * L_cr / (L_cr + b)
    return χc
'''

'''
def calc_BWR_CPR(c, n):
    pass

