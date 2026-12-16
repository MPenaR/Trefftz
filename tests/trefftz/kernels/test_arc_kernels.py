import pytest
from numpy.testing import assert_allclose
import trefftz.dg.kernels.serial.arc_kernels as exact
import trefftz.dg.numerical.kernels_scipy as numerical
from ...data import TOL, DIRECTIONS, ARC_1, k, n_1, n_2


@pytest.mark.parametrize('d_m', DIRECTIONS)
@pytest.mark.parametrize('d_n', DIRECTIONS)
def test_Iuv_arc(d_m, d_n):

    I_exact = exact.I_uv(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    I_num = numerical.I_uv_arc(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    assert_allclose(I_num, I_exact, rtol=TOL, atol=TOL)


@pytest.mark.parametrize('d_m', DIRECTIONS)
@pytest.mark.parametrize('d_n', DIRECTIONS)
def test_Iduv_arc(d_m, d_n):
    I_exact = exact.I_duv(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    I_num = numerical.I_duv_arc(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    assert_allclose(I_num, I_exact, rtol=TOL, atol=TOL)


@pytest.mark.parametrize('d_m', DIRECTIONS)
@pytest.mark.parametrize('d_n', DIRECTIONS)
def test_Iudv_arc(d_m, d_n):
    I_exact = exact.I_udv(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    I_num = numerical.I_udv_arc(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
    assert_allclose(I_num, I_exact, rtol=TOL, atol=TOL)


# @pytest.mark.parametrize('d_m', DIRECTIONS)
# @pytest.mark.parametrize('d_n', DIRECTIONS)
# def test_Idudv_arc(d_m, d_n):
#     I_exact = exact.I_dudv(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
#     I_num = numerical.I_dudv_arc(arc=ARC_1, d_u=d_n, d_v=d_m, k=k, n_u=n_1, n_v=n_2)
#     assert_allclose(I_num, I_exact, rtol=TOL, atol=TOL)