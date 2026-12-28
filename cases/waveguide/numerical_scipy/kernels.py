from trefftz.numpy_types import float_array    
import numpy as np
from scipy.integrate import quad as Int
from cases.waveguide.numerical_scipy.NtD import NtD, PI2
from cases.waveguide.NeumannToDirichlet import beta
from numpy import conj, dot

def I_uNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:
    x = lambda t: segment_u["P"][0]
    y = lambda t: H*t


    N = segment_u["N"]
    J = H

    r = lambda t: np.array([x(t), y(t)])

    y_u1 = segment_u["P"][1]
    y_u2 = segment_u["Q"][1]
    u = lambda t: np.exp(1j*k*dot(r(t), d_u)) if y_u1 <= y(t) <= y_u2 else 0.

    y_v1 = segment_v["P"][1]
    y_v2 = segment_v["Q"][1]
    v = lambda t: np.exp(1j*k*dot(r(t), d_v)) if y_v1 <= y(t) <= y_v2 else 0.

    dv_dn = lambda t: 1j*k*dot(d_v, N)*v(t)
    Nv = lambda t: NtD(y(t), dv_dn, k, H, NtD_modes)


    I, _ = Int(lambda t: u(t)*conj(Nv(t))*J, 0, H, complex_func=True)
        
    return I

def I_uNv2(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

    N_v = segment_v["N"]

    I = PI2(segment_u, d_u, k, H, 0)*conj(1j*k*dot(d_v, N_v)*PI2(segment_v, d_v, k, H, 0)/(1j*beta(k, H, 0)))
    for n in range (1, NtD_modes):
        I += PI2(segment_u, d_u, k, H, n)*conj(1j*k*dot(d_v, N_v)*PI2(segment_v, d_v, k, H, n)/(1j*beta(k, H, n)))

    return I





# def I_Nuv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

#     x = segment_u["P"][0]
#     # T = segment_u["T"]
#     N = segment_u["N"]
#     t = np.linspace(0., 1., N_POINTS)
#     y = H*t
#     J = H

#     r = np.column_stack((x*np.ones_like(y), y))

#     mask_u = (y>=segment_u["P"][1]) & (y<=segment_u["Q"][1])
#     u = np.where(mask_u, np.exp(1j*k*dot(r, d_u)), 0.)

#     mask_v = (y>=segment_v["P"][1]) & (y<=segment_v["Q"][1])
#     v = np.where(mask_v, np.exp(1j*k*dot(r, d_v)), 0.)

#     du_dn = 1j*k*dot(d_u, N)*u
#     Nu = NtD(y, du_dn, k, H, NtD_modes)
    
#     I = trapezoid(Nu*conj(v), t)*J
        
#     return I


# def I_NuNv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

#     x = segment_u["P"][0]
#     # T = segment_u["T"]
#     N = segment_u["N"]
#     t = np.linspace(0., 1., N_POINTS)
#     y = H*t
#     J = H

#     r = np.column_stack((x*np.ones_like(y), y))

#     mask_u = (y>=segment_u["P"][1]) & (y<=segment_u["Q"][1])
#     u = np.where(mask_u, np.exp(1j*k*dot(r, d_u)), 0.)

#     mask_v = (y>=segment_v["P"][1]) & (y<=segment_v["Q"][1])
#     v = np.where(mask_v, np.exp(1j*k*dot(r, d_v)), 0.)

#     du_dn = 1j*k*dot(d_u, N)*u
#     Nu = NtD(y, du_dn, k, H, NtD_modes)


#     dv_dn = 1j*k*dot(d_v, N)*v
#     Nv = NtD(y, dv_dn, k, H, NtD_modes)
    
#     I = trapezoid(Nu*conj(Nv), t)*J
        
#     return I


# def I_Nudv(segment_u, segment_v, d_u: float_array, d_v: float_array, k: float, H: float, NtD_modes: int) -> complex:

#     x = segment_u["P"][0]
#     # T = segment_u["T"]
#     N = segment_u["N"]
#     t = np.linspace(0., 1., N_POINTS)
#     y = H*t
#     J = H

#     r = np.column_stack((x*np.ones_like(y), y))

#     mask_u = (y>=segment_u["P"][1]) & (y<=segment_u["Q"][1])
#     u = np.where(mask_u, np.exp(1j*k*dot(r, d_u)), 0.)

#     mask_v = (y>=segment_v["P"][1]) & (y<=segment_v["Q"][1])
#     v = np.where(mask_v, np.exp(1j*k*dot(r, d_v)), 0.)

#     du_dn = 1j*k*dot(d_u, N)*u
#     Nu = NtD(y, du_dn, k, H, NtD_modes)


#     dv_dn = 1j*k*dot(d_v, N)*v
    
#     I = trapezoid(Nu*conj(dv_dn), t)*J
        
#     return I
