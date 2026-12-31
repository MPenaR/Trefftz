from trefftz.numpy_types import float_array    
from cases.open_space.numerical_scipy.NtD import PI, PI_d
from scipy.special import hankel1, h1vp
from numpy import conj, dot

from cases.open_space.NeumannToDirichlet import beta

def I_uNv(arc_u, arc_v, d_u: float_array, d_v: float_array, k: float, NtD_modes: int) -> complex:

    R = arc_u["R"]
    I = 0.
    for n in range (-NtD_modes, NtD_modes+1):
        I += PI(arc_u, d_u, k, n)*conj(PI_d(arc_v, d_v, k, n)/beta(k, n, R))

    return I*R


def I_Nuv(arc_u, arc_v, d_u: float_array, d_v: float_array, k: float, NtD_modes: int) -> complex:

    R = arc_u["R"]

    I = 0.
    for n in range (-NtD_modes, NtD_modes+1):
        I += PI_d(arc_u, d_u, k, n)/beta(k, n, R)*conj(PI(arc_v, d_v, k, n))

    return I*R


def I_NuNv(arc_u, arc_v, d_u: float_array, d_v: float_array, k: float, NtD_modes: int) -> complex:

    R = arc_u["R"]

    I = 0.
    for n in range (-NtD_modes, NtD_modes+1):
        I += PI_d(arc_u, d_u, k, n)/beta(k, n, R)*conj(PI_d(arc_v, d_v, k, n)/beta(k, n, R))

    return I*R


def I_Nudv(arc_u, arc_v, d_u: float_array, d_v: float_array, k: float, NtD_modes: int) -> complex:

    R = arc_u["R"]

    I = 0.
    for n in range (-NtD_modes, NtD_modes+1):
        I += PI_d(arc_u, d_u, k, n)/beta(k, n, R)*conj(PI_d(arc_v, d_v, k, n))

    return I*R
