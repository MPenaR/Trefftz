from trefftz.numpy_types import float_array    
from cases.open_space.numerical_scipy.NtD import PI
from cases.open_space.NeumannToDirichlet import beta
from numpy import conj, dot


def I_uNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    N_v = segment_v["N"]

    I = PI(segment_u, d_u, k, H, 0)*conj(1j*k*dot(d_v, N_v)*PI(segment_v, d_v, k, H, 0)/(1j*beta(k, H, 0)))
    for n in range (1, NtD_modes):
        I += PI(segment_u, d_u, k, H, n)*conj(1j*k*dot(d_v, N_v)*PI(segment_v, d_v, k, H, n)/(1j*beta(k, H, n)))

    return I


def I_Nuv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    N_u = segment_u["N"]

    I = 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*conj(PI(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*conj(PI(segment_v, d_v, k, H, n))

    return I


def I_NuNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    N_u = segment_u["N"]
    N_v = segment_v["N"]

    I = 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*conj(1j*k*dot(d_v, N_v)/(1j*beta(k, H, 0))*PI(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*conj(1j*k*dot(d_v, N_v)/(1j*beta(k, H, n))*PI(segment_v, d_v, k, H, n))

    return I


def I_Nudv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    N_u = segment_u["N"]
    N_v = segment_v["N"]

    I = 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, 0)/(1j*beta(k, H, 0))*conj(1j*k*dot(d_v, N_v)*PI(segment_v, d_v, k, H, 0))
    for n in range (1, NtD_modes):
        I += 1j*k*dot(d_u, N_u)*PI(segment_u, d_u, k, H, n)/(1j*beta(k, H, n))*conj(1j*k*dot(d_v, N_v)*PI(segment_v, d_v, k, H, n))

    return I