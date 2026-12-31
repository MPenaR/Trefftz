import numpy as np
from numpy import pi, cos
from scipy.integrate import quad as Int
from trefftz.numpy_types import float_array
from typing import Callable

def base(n: int, H: float) -> Callable[[float], complex]:
    if n == 0:
        return lambda t: 1/np.sqrt(H)
    else:
        return lambda t: np.cos(n*np.pi*t/H)/np.sqrt(H/2)

def PI(segment, d: float_array, k: float, H: float, n: int) -> complex:
    ''' currently only implemented for f being a localized plane wave
    '''
    M = segment["M"]
    T = segment["T"]
    l = segment["l"]

    x = lambda t: M + t*T*l
    f = lambda t: np.exp(1j*k*np.dot(d, x(t)))

    F, _ = Int(lambda t: f(t)*base(n, H)(x(t)[1]), -1/2, 1/2, complex_func=True )
    return F*l


def PI_d(segment, d: float_array, k: float, H: float, n: int) -> complex:
    ''' currently only implemented for f being a localized plane wave
    '''
    M = segment["M"]
    T = segment["T"]
    l = segment["l"]
    N = segment["N"]

    x = lambda t: M + t*T*l
    f = lambda t: 1j*k*np.dot(d, N)*np.exp(1j*k*np.dot(d, x(t)))

    F, _ = Int(lambda t: f(t)*base(n, H)(x(t)[1]), -1/2, 1/2, complex_func=True )
    return F*l


