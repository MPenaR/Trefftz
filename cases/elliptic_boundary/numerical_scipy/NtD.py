import numpy as np
from numpy import pi, sqrt, conj
from scipy.integrate import quad as Int
from trefftz.numpy_types import float_array
from typing import Callable
from scipy.special import mathieu_cem, mathieu_sem

def ce(n: int, mu: float, x: float) -> float:
    return mathieu_cem(m=n, q=mu, x=x)[0]

def se(n: int, mu: float, x: float) -> float:
    return mathieu_sem(m=n, q=mu, x=x)[0]


def basis(n: int, q: float) -> Callable[[float], float]:
    if n % 2 == 0:
        return lambda t: ce(0, q, t)
    else:
        return lambda t: ce(n, q, t) + se(n, q, t)


def PI(arc, d: float_array, k: float, n: int) -> complex:
    ''' currently only implemented for F being a localized plane wave
    '''

    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    a = arc["a"]
    b = arc["b"]
    
    O = np.array([0., 0.])
    x = lambda theta: O + np.array([a*np.cos(theta), b*np.sin(theta)])
    f = lambda theta: np.exp(1j*k*np.dot(d, x(theta)))

    e = ...

    F, _ = Int(lambda theta: f(theta)*conj(np.exp(1j*n*theta)), theta_1, theta_2, complex_func=True )
    return F/sqrt(2*pi)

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
    return F/sqrt(2*pi)
