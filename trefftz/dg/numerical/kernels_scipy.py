import numpy as np
from trefftz.numpy_types import float_array
from trefftz.dg.exact import PlaneWave
from scipy.integrate import quad as Int
N_POINTS = int(1E6)


def create_numerical_functions(x: float_array, k: float, d_u: float_array, d_v: float_array, N: float_array, n_u: float | complex = 1., n_v: float | complex = 1.):
    u = lambda t: np.exp(1j*k*np.dot(x(t), n_u*d_u))
    v = lambda t: np.exp(1j*k*np.dot(x(t), n_v*d_v))
    du_dn = lambda t: 1j*n_u*k*np.dot(N(t), d_u)*u(t)
    dv_dn = lambda t: 1j*n_v*k*np.dot(N(t), d_v)*v(t)
    return u, v, du_dn, dv_dn


def I_uv_segment(segment,  k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]

    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, N, n_u, n_v)
    integrand = lambda t: u(t)*np.conj(v(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I


def I_uv_arc(arc, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]

    u_r = lambda theta: np.array([np.cos(theta), np.sin(theta)])
    x = lambda theta: R*u_r(theta)
    J = R

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, u_r, n_u, n_v)
    integrand = lambda theta: u(theta)*np.conj(v(theta))*J
    I, _ = Int(integrand, theta_1, theta_2, complex_func=True) 
    return I


def I_duv_segment(segment, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, N, n_u, n_v)
    integrand = lambda t: du_dn(t)*np.conj(v(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I


def I_duv_arc(arc, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]

    u_r = lambda theta: np.array([np.cos(theta), np.sin(theta)])
    x = lambda theta: R*u_r(theta)
    J = R

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, u_r, n_u, n_v)
    integrand = lambda theta: du_dn(theta)*np.conj(v(theta))*J
    I, _ = Int(integrand, theta_1, theta_2, complex_func=True) 
    return I

def I_udv_segment(segment, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, N, n_u, n_v)
    integrand = lambda t: u(t)*np.conj(dv_dn(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I

def I_udv_arc(arc, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]

    u_r = lambda theta: np.array([np.cos(theta), np.sin(theta)])
    x = lambda theta: R*u_r(theta)
    J = R

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, u_r, n_u, n_v)
    integrand = lambda theta: u(theta)*np.conj(dv_dn(theta))*J
    I, _ = Int(integrand, theta_1, theta_2, complex_func=True) 
    return I

def I_dudv_segment(segment, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, N, n_u, n_v)
    integrand = lambda t: du_dn(t)*np.conj(dv_dn(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I


def I_dudv_arc(arc, k: float, d_u: float_array, d_v: float_array, n_u: float | complex = 1., n_v: float | complex = 1.) -> complex:
    theta_1 = arc["theta_1"]
    theta_2 = arc["theta_2"]
    R = arc["R"]

    u_r = lambda theta: np.array([np.cos(theta), np.sin(theta)])
    x = lambda theta: R*u_r(theta)
    J = R

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_u, d_v, u_r, n_u, n_v)
    integrand = lambda theta: du_dn(theta)*np.conj(dv_dn(theta))*J
    I, _ = Int(integrand, theta_1, theta_2, complex_func=True) 
    return I

def I_pw_v_segment(segment,  k: float, planewave: PlaneWave, d_v: float_array, n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    d_inc = planewave.d
    U_inc = planewave.A

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_inc, d_v, N, 1., n_v)
    u_inc = lambda t: U_inc*np.exp(1j*k*np.dot(x(t), d_inc))

    integrand = lambda t: u_inc(t)*np.conj(v(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I

def I_pw_dv_segment(segment,  k: float, planewave: PlaneWave, d_v: float_array, n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    d_inc = planewave.d
    U_inc = planewave.A

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_inc, d_v, N, 1., n_v)
    u_inc = lambda t: U_inc*np.exp(1j*k*np.dot(x(t), d_inc))

    integrand = lambda t: u_inc(t)*np.conj(dv_dn(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I

def I_dpw_v_segment(segment,  k: float, planewave: PlaneWave, d_v: float_array, n_v: float | complex = 1.) -> complex:
    P = segment["P"]
    T = segment["T"]
    l = segment["l"]
    N = lambda t: segment["N"]
    x = lambda t: P + l*t*T
    J = l
    d_inc = planewave.d
    U_inc = planewave.A

    u, v, du_dn, dv_dn = create_numerical_functions(x, k, d_inc, d_v, N, 1., n_v)
    u_inc = lambda t: U_inc*np.exp(1j*k*np.dot(x(t), d_inc))
    du_inc = lambda t: 1j*k*np.dot(d_inc, N(t))*u_inc(t)
 
    integrand = lambda t: du_inc(t)*np.conj(v(t))*J
    I, _ = Int(integrand, 0, 1, complex_func=True) 
    return I
