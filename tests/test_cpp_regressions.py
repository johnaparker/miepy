"""Regression tests for bugs in the C++ backend."""

import warnings

import numpy as np
import pytest
from miepy.cpp import decomposition, flux, forces, interactions, special, tmatrix, vsh_functions, vsh_translation
from scipy import special as scipy_special

import miepy

nm = 1e-9
wavelength = 600 * nm
source = miepy.sources.plane_wave([1, 0])
outgoing = miepy.vsh_mode.outgoing

# --- spherical Bessel functions at small arguments ---


@pytest.mark.parametrize("n", [0, 1, 2, 5, 10, 20])
@pytest.mark.parametrize("derivative", [False, True])
def test_spherical_jn(n, derivative):
    z = np.concatenate([[0, 1e-9], np.logspace(-4, 2, 40)])
    jn = special.spherical_jn(n, z, derivative)
    assert np.allclose(jn, scipy_special.spherical_jn(n, z, derivative), rtol=1e-10, atol=1e-16 * (z > n))


def test_spherical_jn_imaginary_argument():
    """j_n(ix) = i^n*i_n(x), as for the interior of metals."""
    x = np.logspace(-3, 1.5, 30)
    for n in range(12):
        assert np.allclose(
            special.spherical_jn(n, 1j * x), 1j**n * scipy_special.spherical_in(n, x), rtol=1e-10, atol=0
        )


@pytest.mark.parametrize("distance", [0.1, 0.5, 1, 3, 10])
def test_multipole_cross_sections_near_origin(distance):
    """The multipoles must sum to the total cross-section for a particle close to the origin."""
    sol = miepy.sphere_cluster(
        position=[distance * nm, 0, 0],
        radius=20 * nm,
        material=miepy.materials.Ag(),
        source=source,
        wavelength=wavelength,
        lmax=6,
        origin=[0, 0, 0],
    )
    C = sol.cross_sections()
    C_multipole = sol.cross_sections_per_multipole()

    assert np.allclose(np.sum(C_multipole.scattering), C.scattering, rtol=1e-6, atol=0)
    assert np.allclose(np.sum(C_multipole.extinction), C.extinction, rtol=1e-6, atol=0)


def test_interior_field_near_sphere_center():
    """High order multipoles do not contribute to the field at the center of a sphere."""

    def E(lmax):
        sol = miepy.sphere_cluster(
            position=[0, 0, 0],
            radius=75 * nm,
            material=miepy.constant_material(4),
            source=source,
            wavelength=wavelength,
            lmax=lmax,
        )
        return sol.E_field(0, 0, 0.1 * nm)

    assert np.allclose(E(2), E(6), rtol=0, atol=1e-5)


# --- convergence of the iterative solver ---


def low_loss_grid(gap, **kwargs):
    """5x5 grid of low-loss spheres near a plasmon resonance."""
    pos = (50 + gap) * nm * np.array([[x, y, 0] for x in range(5) for y in range(5)])
    return miepy.sphere_cluster(
        position=pos,
        radius=25 * nm,
        material=miepy.constant_material(-2.2 + 0.01j),
        source=source,
        wavelength=400 * nm,
        lmax=2,
        **kwargs,
    )


def test_unconverged_solver_falls_back_to_exact():
    with pytest.warns(RuntimeWarning, match="did not converge"):
        sol = low_loss_grid(gap=2)
    exact = low_loss_grid(gap=2, method=miepy.solver.exact)

    assert np.allclose(sol.p_inc, exact.p_inc, rtol=0, atol=1e-4 * np.max(np.abs(exact.p_inc)))


def test_unconverged_solver_falls_back_to_exact_gpu():
    pytest.importorskip("jax")
    with miepy.backends.backend("gpu"), pytest.warns(RuntimeWarning, match="did not converge"):
        sol = low_loss_grid(gap=2)
    exact = low_loss_grid(gap=2, method=miepy.solver.exact)

    assert np.allclose(sol.p_inc, exact.p_inc, rtol=0, atol=1e-4 * np.max(np.abs(exact.p_inc)))


def test_preconditioned_solver_falls_back_to_exact():
    sol = low_loss_grid(gap=2, method=miepy.solver.exact)
    A = miepy.interactions.sphere_aggregate_tmatrix(sol.position, sol.mie_scat, sol.material_data.k_b)
    blocks, size = miepy.interactions.build_block_preconditioner_sphere(sol.mie_scat, sol.lmax)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p_inc = miepy.interactions.solve_linear_system(A, sol.p_src, miepy.solver.bicgstab, blocks, size)

    assert np.allclose(p_inc, sol.p_inc, rtol=0, atol=1e-4 * np.max(np.abs(sol.p_inc)))


def test_converged_solver_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        low_loss_grid(gap=30)


@pytest.mark.parametrize("method", [miepy.solver.bicgstab, miepy.solver.exact])
@pytest.mark.parametrize("size", [1, 2, 3, 4, 8, 12, 16])
def test_solve_small_system(size, method):
    """Systems with fewer rows than threads crashed on Windows due to misaligned AVX instructions."""
    rng = np.random.default_rng(0)
    A = (rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))) / (10 * size)
    b = rng.normal(size=size) + 1j * rng.normal(size=size)
    x = interactions.solve_linear_system(A, b, method)

    assert np.allclose(x + A @ x, b, rtol=0, atol=1e-4)


def test_unsolvable_system_warns():
    with pytest.warns(RuntimeWarning, match="could not be solved"):
        interactions.solve_linear_system(
            np.full((4, 4), np.nan, dtype=complex), np.ones(4, dtype=complex), miepy.solver.bicgstab
        )


# --- invalid arguments must raise an exception, rather than crash the process ---


def z(*shape):
    return np.zeros(shape, dtype=complex)


def ones(*shape):
    return np.ones(shape)


pos = np.array([[0, 0, 0], [0, 0, 1.0]])
bicgstab = miepy.solver.bicgstab
exact = miepy.solver.exact

invalid_calls = {
    "spherical_jn order": lambda: special.spherical_jn(-1, 1),
    "spherical_yn order": lambda: special.spherical_yn(-1, 1),
    "legendre order": lambda: special.associated_legendre(-1, 0, 0.5),
    "tau_func order": lambda: special.tau_func(-1, 0, 0.5),
    "wigner_3j": lambda: special.wigner_3j(-1, 1, 1, 0, 0, 0),
    "a_func": lambda: special.a_func(0, 1, 0, 1, -1),
    "vsh_electric mode": lambda: vsh_functions.vsh_electric(1, 2, outgoing, 1, 0.5, 0.5, 1),
    "vsh_magnetic mode": lambda: vsh_functions.vsh_magnetic(1, 2, outgoing, 1, 0.5, 0.5, 1),
    "expand_E_cluster points": lambda: vsh_functions.expand_E_cluster(
        pos, z(2, 6), outgoing, ones(9), ones(1), ones(1), 1
    ),
    "expand_E_cluster particles": lambda: vsh_functions.expand_E_cluster(
        pos, z(3, 6), outgoing, ones(2), ones(2), ones(2), 1
    ),
    "translation mode": lambda: vsh_translation.vsh_translation(5, 1, 0, 1, 1, 0.5, 0.5, 1, outgoing),
    "translation order": lambda: vsh_translation.vsh_translation(0, -1, 0, 1, 1, 0.5, 0.5, 1, outgoing),
    "translation_numpy mode": lambda: vsh_translation.vsh_translation_numpy(
        5, 1, 0, 1, ones(1), ones(1), ones(1), 1, outgoing
    ),
    "translation_numpy size": lambda: vsh_translation.vsh_translation_numpy(
        0, 1, 0, 1, ones(1), ones(9), ones(1), 1, outgoing
    ),
    "translation_eigen size": lambda: vsh_translation.vsh_translation_eigen(
        0, 1, 0, 1, ones(9), ones(9), ones(1), 1, outgoing
    ),
    "translation_lambda mode": lambda: vsh_translation.vsh_translation_lambda(5, 1, 0, 1, outgoing),
    "translation_lambda_py size": lambda: vsh_translation.vsh_translation_lambda_py(
        0, 1, 0, 1, ones(1), ones(9), ones(1), 1, outgoing
    ),
    "solve size": lambda: interactions.solve_linear_system(z(4, 4), z(3), bicgstab),
    "solve size, exact": lambda: interactions.solve_linear_system(z(4, 4), z(3), exact),
    "solve not square": lambda: interactions.solve_linear_system(z(3, 4), z(3), exact),
    "solve preconditioner": lambda: interactions.solve_linear_system(z(4, 4), z(4), bicgstab, z(2, 2), 2),
    "bicgstab": lambda: interactions.bicgstab(z(4, 4), z(3), 10, 1e-5),
    "bicgstab_profiled": lambda: interactions.bicgstab_profiled(z(4, 4), z(3)),
    "bicgstab_preconditioned": lambda: interactions.bicgstab_preconditioned_profiled(z(4, 4), z(4) + 1, z(2, 2), 0),
    "sphere_aggregate_tmatrix": lambda: interactions.sphere_aggregate_tmatrix(pos, z(1, 4), 1),
    "particle_aggregate_tmatrix": lambda: interactions.particle_aggregate_tmatrix(pos, z(1, 36), 1),
    "particle_aggregate_tmatrix size": lambda: interactions.particle_aggregate_tmatrix(pos, z(2, 40), 1),
    "reflection_matrix_nia": lambda: interactions.reflection_matrix_nia(pos, z(1, 4), 1, 1j, -1),
    "force": lambda: forces.force(z(6), z(2), 1),
    "torque": lambda: forces.torque(z(6), z(2), 1),
    "force_all": lambda: forces.force_all(z(4, 6), z(2, 6), 1),
    "torque_all": lambda: forces.torque_all(z(4, 6), z(2, 6), 1),
    "particle_cross_sections": lambda: flux.particle_cross_sections(z(6), z(2), z(6), 1),
    "cluster_cross_sections": lambda: flux.cluster_cross_sections(z(6), z(2), 1),
    "trapz": lambda: decomposition.trapz(ones(2), z(9)),
    "trapz_2d": lambda: decomposition.trapz_2d(ones(3), ones(9), z(3, 3)),
    "integrate_phase rmax": lambda: decomposition.integrate_phase(
        ones(3, 2, 2), ones(3), 1, 99, ones(2), ones(2), z(2, 3, 2, 2)
    ),
    "integrate_phase rhat": lambda: decomposition.integrate_phase(
        ones(3, 1, 1), ones(3), 1, 3, ones(2), ones(2), z(2, 3, 2, 2)
    ),
    "ellipsoid lmax": lambda: tmatrix.compute_ellipsoid(1, 0.8, 0.7, 1, 1.5, 0),
    "spheroid Nint": lambda: tmatrix.compute_spheroid(1, 0.8, 1, 1.5, 2, 0),
    "prism sides": lambda: tmatrix.compute_regular_prism(2, 0.8, 0.7, 1, 1.5, 2),
    "diagnostic_Q m": lambda: tmatrix.diagnostic_Q_matrices_spheroid(1, 0.8, 1, 1.5, -1, 2, 20),
}


@pytest.mark.parametrize("call", invalid_calls.values(), ids=invalid_calls.keys())
def test_invalid_arguments_raise(call):
    with pytest.raises(ValueError):
        call()


def test_special_function_limits():
    """Valid arguments at the edges of the domain that used to abort the process."""
    assert special.spherical_yn(1, 0) == -np.inf
    assert np.isclose(special.spherical_yn(0, 1, derivative=True), scipy_special.spherical_yn(0, 1, derivative=True))
    assert np.isclose(special.riccati_1(0, 1, derivative=True), np.cos(1))
    assert np.isclose(special.riccati_2(0, 1, derivative=True), -np.sin(1))
    assert special.riccati_1(200, 0.01) == 0
    assert np.isnan(special.associated_legendre(2, 0, 1.0000001))
    assert special.associated_legendre(2, 3, 0.5) == special.pi_func(2, 3, 0.5) == special.tau_func(2, 3, 0.5) == 0


@pytest.mark.parametrize("theta", [1e-12, 1e-9, 1e-6])
def test_angular_functions_near_poles(theta):
    for n in range(1, 6):
        for m in (-1, 1):
            for func in (special.pi_func, special.tau_func):
                assert np.isclose(func(n, m, theta), func(n, m, 0), rtol=1e-9)
                assert np.isclose(func(n, m, np.pi - theta), func(n, m, np.pi), rtol=1e-9)


def test_expand_E_cluster():
    rng = np.random.default_rng(0)
    p = rng.normal(size=(2, 8)) + 1j * rng.normal(size=(2, 8))
    x, y, z = rng.normal(size=(3, 10))
    r, theta, phi = miepy.coordinates.cart_to_sph(x, y, z)
    for mode in (outgoing, miepy.vsh_mode.incident):
        E_sph = miepy.expand_E(p, 2, mode)(r, theta, phi)
        E = vsh_functions.expand_E_cluster(np.zeros((1, 3)), p.reshape(1, -1), mode, x, y, z, 2)
        assert np.allclose(E, miepy.coordinates.vec_sph_to_cart(E_sph, theta, phi), rtol=1e-10)


def test_vsh_translation_eigen():
    args = (1, 2, 0, 1, ones(1), ones(1), ones(1), 1, outgoing)
    assert np.allclose(
        vsh_translation.vsh_translation_eigen(*args), vsh_translation.vsh_translation_numpy(*args), rtol=1e-12
    )


# --- interpolation at the edges of the grid ---


@pytest.mark.parametrize("axis", [np.linspace(0, 1, 5), np.array([0, 0.1, 0.4, 1])])
def test_grid_interpolate(axis):
    def f(x, y):
        return 1 + x + 10 * y

    X, Y = np.meshgrid(axis, axis, indexing="ij")
    data = f(X, Y)[..., np.newaxis].astype(complex)

    # includes the last grid point along each axis
    pts = np.array([X.flatten(), Y.flatten()]).T
    pts = np.vstack([pts, np.random.default_rng(0).uniform(0, 1, size=(50, 2))])
    vals = decomposition.grid_interpolate([axis, axis], data, pts)
    assert np.allclose(vals[:, 0], f(*pts.T), rtol=1e-12)

    outside = np.array([[1.01, 0.5], [0.5, 1.2], [-0.01, 0.5], [np.nan, 0.5], [1e300, 0]])
    assert np.all(decomposition.grid_interpolate([axis, axis], data, outside, fill_value=7) == 7)


def test_grid_interpolate_invalid_grid():
    axis = np.linspace(0, 1, 3)
    for grid, shape, pts in [
        ([axis[:1], axis], (1, 3, 1), ones(1, 2)),
        ([axis[::-1], axis], (3, 3, 1), ones(1, 2)),
        ([axis, axis], (2, 3, 1), ones(1, 2)),
        ([axis, axis], (3, 3, 1), ones(1, 1)),
    ]:
        with pytest.raises(ValueError):
            decomposition.grid_interpolate(grid, z(*shape), pts)


def test_grid_interpolate_source_outside_of_grid():
    beam = miepy.sources.gaussian_beam(width=200 * nm, polarization=[1, 0])
    axis = np.linspace(-100, 100, 3) * nm
    interp = miepy.sources.grid_interpolate_source(beam, [axis, axis, 0])
    k = 2 * np.pi / wavelength

    corner = np.array([[100 * nm, 100 * nm, 0]])
    assert np.allclose(interp.structure(corner, k, 1), beam.structure(corner, k, 1), rtol=1e-10)
    with pytest.raises(ValueError, match="within the grid"):
        interp.structure(np.array([[101 * nm, 0, 0]]), k, 1)
