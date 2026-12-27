"""Exact physical constants (CGS) for ULXP accretion, magnetic field, and radiative transfer."""
import math

# Fundamental constants (CODATA 2018 / IAU 2015, CGS)
G = 6.67430e-8            # cm^3 g^-1 s^-2
C = 2.99792458e10         # cm s^-1
M_SUN = 1.98847e33        # g
H_PLANCK = 6.62607015e-27 # erg s
HBAR = H_PLANCK / (2.0 * math.pi)
K_B = 1.380649e-16        # erg K^-1
SIGMA_SB = 5.670374419e-5 # erg cm^-2 s^-1 K^-4
A_RAD = 4.0 * SIGMA_SB / C  # erg cm^-3 K^-4
M_E = 9.1093837015e-28    # g
M_P = 1.67262192369e-24   # g
E_CHARGE = 4.80320471257e-10  # esu
SIGMA_T = 6.6524587321e-25    # cm^2
KEV_TO_ERG = 1.602176634e-9   # erg / keV
YR_TO_SEC = 365.25 * 86400.0  # s / yr

# Plasma & QED scales (fully ionized solar-mix plasma, Mushtukov+15 / Chashkina+19 / Brice+21)
MU_E = 1.17               # nucleons per electron (X=0.70, Y=0.28, Z=0.02 -> 2/(1+X)=1.176)
MU_GAS = 0.62             # mean molecular weight per particle
KAPPA_T = SIGMA_T / (MU_E * M_P)  # ~0.340 cm^2 g^-1 (matches Chashkina+19 & Mushtukov+15)
B_QED = (M_E**2 * C**3) / (E_CHARGE * HBAR)  # 4.414e13 G
E_CYC_12_KEV = (HBAR * E_CHARGE * 1.0e12) / (M_E * C * KEV_TO_ERG)  # 11.5768 keV per 10^12 G

# Fiducial Neutron Star parameters
M_NS_FID = 1.4 * M_SUN
R_NS_FID = 1.0e6          # 10 km in cm

def ns_moment_of_inertia(M_ns=M_NS_FID, R_ns=R_NS_FID):
    """Lattimer & Schutz (2005) / standard NS moment of inertia I (g cm^2).
    For M=1.4 M_sun, R=10 km: beta = GM/(Rc^2) = 0.2067, I ~ 1.11e45 g cm^2.
    (Standard canonical I_45 = 1.0-1.5e45 g cm^2.)
    """
    beta = G * M_ns / (R_ns * C**2)
    return 0.237 * M_ns * R_ns**2 * (1.0 + 4.2 * beta + 90.0 * beta**4)

def l_edd_ns(M_ns=M_NS_FID, kappa=KAPPA_T):
    """Classical non-magnetic Eddington luminosity 4*pi*G*M*c / kappa."""
    return 4.0 * math.pi * G * M_ns * C / kappa

def mdot_edd_chashkina(M_ns=M_NS_FID, kappa=KAPPA_T):
    """Chashkina et al. (2019) Eq. (C.6): Mdot_Edd = 4*pi*G*M / (c*kappa) = L_Edd / c^2."""
    return 4.0 * math.pi * G * M_ns / (C * kappa)

def mdot_edd_acc(M_ns=M_NS_FID, R_ns=R_NS_FID, kappa=KAPPA_T):
    """Accretion Eddington rate: Mdot such that GM*Mdot/R_ns = L_Edd."""
    return l_edd_ns(M_ns, kappa) * R_ns / (G * M_ns)

def r_corotation(P_s, M_ns=M_NS_FID):
    """Corotation radius R_co = (G*M*P^2 / (4*pi^2))^(1/3) in cm."""
    return (G * M_ns * P_s**2 / (4.0 * math.pi**2))**(1.0 / 3.0)

def r_alfven(mu, Mdot, M_ns=M_NS_FID):
    """Spherical Alfven radius R_A = (mu^2 / (Mdot * sqrt(2*G*M)))^(2/7) in cm.
    Note Chashkina+19 Eq. (22) includes an extra factor of 1/2 inside the denominator:
    R_A,Ch = (mu^2 / (2 * Mdot * sqrt(2*G*M)))^(2/7) = 2^(-2/7) * R_A,std.
    We define r_alfven_chashkina explicitly to avoid factor-of-2 confusion.
    """
    return (mu**2 / (Mdot * math.sqrt(2.0 * G * M_ns)))**(2.0 / 7.0)

def r_alfven_chashkina(mu, Mdot, M_ns=M_NS_FID):
    """Chashkina et al. (2019) Eq. (22): R_A = (mu^2 / (2*Mdot*sqrt(2*G*M)))^(2/7)."""
    return (mu**2 / (2.0 * Mdot * math.sqrt(2.0 * G * M_ns)))**(2.0 / 7.0)
