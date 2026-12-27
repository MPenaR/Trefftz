import numpy as np
from numpy import pi, cos, sqrt
from scipy.integrate import quad as Int
from cases.waveguide.NeumannToDirichlet import beta
from typing import Callable


def PI(f: Callable[[float], complex], k: float, H: float, t: int) -> complex:
    if t == 0:
        F, _ =  Int(lambda y: f(y)*1/np.sqrt(H), 0, H, complex_func=True)
    else:
        F, _ = Int(lambda y: f(y)*cos(t*pi*y/H)/np.sqrt(H/2), 0, H, complex_func=True )
    return F



def NtD(y: float, du_dn: Callable[[float], np.complex128], k: float, H: float, NtD_modes: int) -> complex:

    u = PI(du_dn, k, H, 0)/sqrt(H)/(1j*beta(k, H, 0)) +sum([ PI(du_dn, k, H, t)/(1j*beta(k, H, t))*cos(t*pi*y/H)/np.sqrt(H/2) for t in range(1, NtD_modes)])
    return u
