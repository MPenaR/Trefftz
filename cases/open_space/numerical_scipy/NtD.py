import numpy as np
from numpy import pi, sqrt, conj
from scipy.integrate import quad as Int
from trefftz.numpy_types import float_array


def PI(arc, d: float_array, k: float, n: int) -> complex:
    ''' currently only implemented for F being a localized plane wave
    '''

    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]
    
    O = np.array([0., 0.])
    x = lambda theta: O + R*np.array([np.cos(theta), np.sin(theta)])
    f = lambda theta: np.exp(1j*k*np.dot(d, x(theta)))

    F, _ = Int(lambda theta: f(theta)*conj(np.exp(1j*n*theta)), theta_1, theta_2, complex_func=True )
    return F*R/sqrt(2*pi)

def PI_d(arc, d: float_array, k: float, n: int) -> complex:
    ''' currently only implemented for F being a localized plane wave
    '''

    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]
    
    O = np.array([0., 0.])

    N = lambda theta: np.array([np.cos(theta), np.sin(theta)])
    x = lambda theta: O + R*np.array([np.cos(theta), np.sin(theta)])
    f = lambda theta: 1j*k*np.dot(d, N(theta))*np.exp(1j*k*np.dot(d, x(theta)))

    F, _ = Int(lambda theta: f(theta)*conj(np.exp(1j*n*theta)), theta_1, theta_2, complex_func=True )
    return F*R/sqrt(2*pi)



# def NtD(y: float, du_dn: Callable[[float], np.complex128], k: float, H: float, NtD_modes: int) -> complex:

#     u = PI(du_dn, k, H, 0)/sqrt(H)/(1j*beta(k, H, 0)) +sum([ PI(du_dn, k, H, t)/(1j*beta(k, H, t))*cos(t*pi*y/H)/np.sqrt(H/2) for t in range(1, NtD_modes)])
#     return u
