from trefftz.numpy_types import float_array    
from cases.waveguide.numerical_scipy.NtD import PI, PI_d
from cases.waveguide.NeumannToDirichlet import beta
import numpy as np


def I_uNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    I = PI(segment_u, d_u, k, H, 0)*np.conj(PI_d(segment_v, d_v, k, H, 0)/(1j*beta(k, H, 0)))
    for n in range (1, NtD_modes):
        I += PI(segment_u, d_u, k, H, n)*np.conj(PI_d(segment_v, d_v, k, H, n)/(1j*beta(k, H, n)))

    return I


def I_Nuv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:
    I = PI_d(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*np.conj(PI(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += PI_d(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*np.conj(PI(segment_v, d_v, k, H, n))

    return I


def I_NuNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:
    I = PI_d(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*np.conj(1/(1j*beta(k, H, 0))*PI_d(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += PI_d(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*np.conj(1/(1j*beta(k, H, n))*PI_d(segment_v, d_v, k, H, n))

    return I


def I_Nudv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:
    I = PI_d(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*np.conj(PI_d(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += PI_d(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*np.conj(PI_d(segment_v, d_v, k, H, n))

    return I