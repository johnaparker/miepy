"""Regression tests for fields, sources, lattices and interfaces.

Wherever possible, the reference is independent of the convention being tested: Maxwell's equations,
boundary conditions, energy conservation, or a second system that must be equivalent.
"""

import warnings

import numpy as np
import pytest

import miepy

nm = 1e-9
wavelength = 600 * nm
k = 2 * np.pi / wavelength
glass = miepy.constant_material(index=1.5)
absorbing = miepy.constant_material(index=3 + 0.5j)
water = miepy.materials.water()
vacuum = miepy.materials.vacuum()
plane_wave = miepy.sources.plane_wave
x_polarized = plane_wave.from_string(polarization="x")

directions = ["x", "y", "z", "-x", "-y", "-z"]
pair = np.array([[0, 0, 0], [300 * nm, 0, 50 * nm]])


def make_sphere_cluster(material=glass, position=pair, **kwargs):
    args = dict(radius=100 * nm, source=x_polarized, wavelength=wavelength, lmax=3)
    return miepy.sphere_cluster(position=position, material=material, **{**args, **kwargs})


def make_cluster(material=glass, position=pair, **kwargs):
    particles = [miepy.sphere(p, 100 * nm, material) for p in position]
    args = dict(source=x_polarized, wavelength=wavelength, lmax=3)
    return miepy.cluster(particles=particles, **{**args, **kwargs})


def curl(field, point, h=1 * nm):
    """Curl of a vector field at a point, using central differences."""
    J = np.array([(field(*(point + h * e)) - field(*(point - h * e))) / (2 * h) for e in np.eye(3)])
    return np.array([J[1, 2] - J[2, 1], J[2, 0] - J[0, 2], J[0, 1] - J[1, 0]])


### interior fields


@pytest.mark.parametrize("field", ["E_field", "H_field"])
def test_cluster_interior_fields_of_spheres(field):
    """The interior fields of spheres are the same for miepy.cluster and miepy.sphere_cluster."""
    points = np.array([[50, 20, 10], [-30, 60, 40], [310, 20, 30], [150, 0, 200]]).T * nm
    C1 = make_cluster(medium=water, method=miepy.solver.exact)
    C2 = make_sphere_cluster(medium=water, method=miepy.solver.exact)
    assert np.allclose(getattr(C1, field)(*points), getattr(C2, field)(*points), rtol=0, atol=1e-12)


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_tangential_field_continuity(make):
    """The tangential E and H fields are continuous across the surface of a sphere."""
    sol = make(position=[[0, 0, 0]], lmax=8)
    theta, phi = np.array([0.4, 1.3, 2.5]), np.array([0.2, 2.0, 4.0])
    for field in (sol.E_field, sol.H_field):
        inside, outside = (field(r, theta, phi, spherical=True)[1:] for r in (99.999 * nm, 100.001 * nm))
        assert np.allclose(inside, outside, rtol=0, atol=1e-3)


@pytest.mark.parametrize(
    "particle",
    [
        miepy.spheroid([0, 0, 0], 50 * nm, 100 * nm, glass),
        miepy.core_shell([0, 0, 0], 60 * nm, 40 * nm, glass, absorbing),
    ],
)
@pytest.mark.parametrize("field", ["E_field", "H_field"])
def test_cluster_unknown_fields_are_nan(particle, field):
    """Only the fields of spheres are known within the circumscribing sphere. Others are NaN, with a warning."""
    sol = miepy.cluster(particles=particle, source=x_polarized, wavelength=wavelength, lmax=2)
    func = getattr(sol, field)
    x = np.array([80, 120]) * nm

    with pytest.warns(RuntimeWarning, match="circumscribing sphere"):
        F = func(x, 0 * x, 0 * x)
    assert np.isnan(F[:, 0]).all()
    assert np.isfinite(F[:, 1]).all()

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.isfinite(func(x, 0 * x, 0 * x, interior=False)).all()
        assert not func(x, 0 * x, 0 * x, mask=True)[:, 0].any()
        assert np.isfinite(func(x[1:], 0 * x[1:], 0 * x[1:])).all()


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
@pytest.mark.parametrize("field", ["E_field", "H_field"])
def test_fields_at_center(make, field):
    """The field at the center of a sphere is the average of the fields around it, without any warnings."""
    func = getattr(make(), field)
    d = 1 * nm
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        center = func(0.0, 0.0, 0.0)
        on_grid = func(np.array([0, d]), np.zeros(2), np.zeros(2))[:, 0]
    average = (func(d, 0.0, 0.0) + func(-d, 0.0, 0.0)) / 2

    assert np.allclose(center, average, rtol=0, atol=1e-3)
    assert np.allclose(center, on_grid)


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_fields_inside_perfect_conductor(make):
    sol = make(material=miepy.materials.metal())
    x = np.array([0, 20, 90]) * nm
    assert not sol.E_field(x, 0 * x, 0 * x).any()
    assert not sol.H_field(x, 0 * x, 0 * x).any()


### magnetic materials


def magnetic_cross_sections(eps, mu, medium=vacuum):
    """Scattering cross-section of the same sphere for each of the available solvers."""
    radius, lmax = 100 * nm, 4
    material = miepy.constant_material(eps, mu)
    kwargs = dict(source=x_polarized, wavelength=wavelength, lmax=lmax, medium=medium)
    layers = miepy.core_shell([0, 0, 0], 60 * nm, 40 * nm, material, material)
    return [
        miepy.single_mie_sphere(radius, material, wavelength, lmax, medium=medium).cross_sections().scattering[0],
        miepy.sphere_cluster(position=[0, 0, 0], radius=radius, material=material, **kwargs).cross_sections().scattering,
        miepy.cluster(particles=miepy.sphere([0, 0, 0], radius, material), **kwargs).cross_sections().scattering,
        miepy.cluster(particles=layers, **kwargs).cross_sections().scattering,
    ]


@pytest.mark.parametrize("eps, mu", [(4, 1), (4, 2), (3 + 0.2j, 1.5 + 0.1j)])
def test_magnetic_sphere_duality(eps, mu):
    """Swapping eps and mu exchanges the E and H fields, so the cross-section is the same."""
    C1, C2 = magnetic_cross_sections(eps, mu), magnetic_cross_sections(mu, eps)
    assert np.allclose(C1 + C2, C1[0], rtol=1e-8, atol=0)


def test_magnetic_medium():
    """Only eps*mu and mu relative to the medium matter if the wavelength in the medium is the same."""
    C1 = magnetic_cross_sections(8, 3, medium=miepy.constant_material(2, 1.5))
    C2 = magnetic_cross_sections(12, 2, medium=miepy.constant_material(3, 1))
    assert np.allclose(C1 + C2, C1[0], rtol=1e-8, atol=0)


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_magnetic_sphere_fields(make):
    """No backscattering for eps = mu (Kerker's condition), and tangential E and H are continuous at the surface."""
    position = [[0, 0, 0]]
    sol = make(miepy.constant_material(3, 3), position)
    forward, backward = np.linalg.norm(sol.E_angular(np.array([0, np.pi]), np.zeros(2)), axis=0)
    assert backward < 1e-10 * forward

    sol = make(miepy.constant_material(2.5, 1.8), position, lmax=8)
    theta, phi = np.array([0.4, 1.3, 2.5]), np.array([0.2, 2.0, 4.0])
    for field in (sol.E_field, sol.H_field):
        inside, outside = (field(r, theta, phi, spherical=True)[1:] for r in (99.999 * nm, 100.001 * nm))
        assert np.allclose(inside, outside, rtol=0, atol=1e-3)


def test_magnetic_sphere_cluster_particle():
    material = miepy.constant_material(3, 1.5)
    medium = miepy.constant_material(1.5, 1.2)
    position = np.array([[-60, 0, 0], [60, 0, 0]]) * nm
    kwargs = dict(source=x_polarized, wavelength=wavelength, medium=medium, lmax=5)
    particle = miepy.sphere_cluster_particle(position, 50 * nm, material, lmax=5)
    C1 = miepy.cluster(particles=particle, **kwargs).cross_sections()
    C2 = miepy.sphere_cluster(position=position, radius=50 * nm, material=material, **kwargs).cross_sections()
    assert np.allclose(C1.scattering, C2.scattering, rtol=1e-3, atol=0)


@pytest.mark.parametrize("mu, mu_medium", [(2, 1), (1, 2)])
def test_magnetic_non_spherical_particle(mu, mu_medium):
    particle = miepy.spheroid([0, 0, 0], 50 * nm, 100 * nm, miepy.constant_material(4, mu))
    with pytest.raises(NotImplementedError, match="permeability"):
        miepy.cluster(
            particles=particle,
            source=x_polarized,
            wavelength=wavelength,
            lmax=2,
            medium=miepy.constant_material(1, mu_medium),
        )


### far-fields


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_angular_fields_conserve_energy(make):
    """The default E_angular and H_angular are far-fields: they carry the scattered power."""
    sol = make(lmax=4)
    cos_theta, weights = np.polynomial.legendre.leggauss(20)
    phi = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    THETA, PHI = np.meshgrid(np.arccos(cos_theta), phi, indexing="ij")
    radius = 1e6 * wavelength

    for field in (sol.E_angular, sol.H_angular):
        intensity = np.sum(np.abs(field(THETA, PHI)) ** 2, axis=0) * radius**2
        C = np.sum(weights[:, np.newaxis] * intensity) * 2 * np.pi / len(phi)
        assert np.isclose(C, sol.cross_sections().scattering, rtol=1e-5, atol=0)


def test_microscope_is_independent_of_solver():
    x = np.linspace(-300, 300, 3) * nm
    images = [
        make(method=miepy.solver.exact).microscope(x, 0 * x, sampling=15)
        for make in (make_cluster, make_sphere_cluster)
    ]
    assert np.allclose(*images, rtol=0, atol=1e-8 * np.abs(images[0]).max())


### periodic lattices


@pytest.mark.parametrize("axis, theta", [("x", 0), ("x", 0.7), ("y", 0.7), ("z", 0.7)])
def test_lattice_supercell(axis, theta):
    """One sphere per period is identical to two spheres per doubled period."""
    period = 350 * nm
    step = period * np.array([axis == name for name in "xyz"], dtype=float)
    symmetry = getattr(miepy.symmetry, f"{axis}_translation_1d")
    source = plane_wave([1, 0.6j], theta=theta, phi=0.4)

    def solve(position, period):
        return miepy.sphere_cluster(
            position=position,
            radius=90 * nm,
            material=absorbing,
            source=source,
            wavelength=wavelength,
            lmax=1,
            symmetry=symmetry(period),
            method=miepy.solver.exact,
        ).p_inc

    p1 = solve([0, 0, 0], period)
    p2 = solve([0 * step, step], 2 * period)
    bloch_phase = np.exp(1j * k * source.k_hat @ step)
    assert np.allclose(p2[0], p1[0], rtol=0, atol=1e-3)
    assert np.allclose(p2[1], bloch_phase * p1[0], rtol=0, atol=1e-3)


### interfaces


@pytest.mark.parametrize("z", [0, 130 * nm, -170 * nm])
@pytest.mark.parametrize("theta", [0, 0.6, np.pi - 0.6, np.pi, -0.6])
def test_plane_wave_interface_boundary_conditions(z, theta):
    """Tangential E and H are continuous across the interface, wherever it is placed."""
    n1, n2 = 1.33, 1.7
    medium = miepy.constant_material(index=n1)
    interface = miepy.interface(miepy.constant_material(index=n2), z=z)
    incident = plane_wave([1, 0.5j], theta=theta, phi=0.3, phase=0.2)
    reflected = incident.reflect(interface, medium, wavelength)
    transmitted = incident.transmit(interface, medium, wavelength)
    point = (70 * nm, -40 * nm, z)

    E1 = incident.E_field(*point, n1 * k) + reflected.E_field(*point, n1 * k)
    H1 = n1 * (incident.H_field(*point, n1 * k) + reflected.H_field(*point, n1 * k))
    assert np.allclose(E1[:2], transmitted.E_field(*point, n2 * k)[:2], rtol=0, atol=1e-12)
    assert np.allclose(H1[:2], n2 * transmitted.H_field(*point, n2 * k)[:2], rtol=0, atol=1e-12)


def test_interface_translation_invariance():
    """Moving the sphere and the interface together does not change the cross-sections."""

    def cross_sections(z):
        interface = miepy.interface(miepy.constant_material(index=1.7), z=z)
        return make_sphere_cluster(
            absorbing, [0, 0, z - 400 * nm], medium=water, interface=interface
        ).cross_sections()

    assert np.allclose(cross_sections(0), cross_sections(250 * nm), rtol=1e-6, atol=0)


def test_interface_mirror_symmetry():
    """A sphere above the interface, lit from above, is the mirror image of a sphere below it, lit from below."""

    def solve(z, theta, polarization):
        return make_sphere_cluster(
            absorbing,
            [0, 0, z],
            medium=water,
            source=plane_wave(polarization, theta=theta, phi=0.3),
            interface=miepy.interface(miepy.constant_material(index=1.7)),
            method=miepy.solver.exact,
        )

    below = solve(-200 * nm, 0.5, [1, 0.5j])
    above = solve(200 * nm, np.pi - 0.5, [-1, 0.5j])
    assert np.allclose(below.cross_sections(), above.cross_sections(), rtol=1e-8, atol=0)
    F1, F2 = below.force()[0], above.force()[0]
    assert np.allclose(F1, F2 * [1, 1, -1], rtol=0, atol=1e-8 * np.linalg.norm(F1))


@pytest.mark.parametrize("theta", [np.pi, 0])
def test_normal_incidence_reflection(theta):
    interface = miepy.interface(glass)
    assert np.allclose(interface.reflection_coefficients(theta, wavelength, vacuum), [0.2, -0.2])


@pytest.mark.parametrize("theta, direction", [(0.9, 1), (np.pi - 0.9, -1), (-0.9, 1)])
def test_total_internal_reflection(theta, direction):
    """All of the power is reflected, and the transmitted wave decays away from the interface."""
    interface = miepy.interface(vacuum)
    r = np.array(interface.reflection_coefficients(theta, wavelength, glass))
    assert np.allclose(np.abs(r), 1)

    almost_lossless = miepy.interface(miepy.constant_material(index=1 + 1e-9j))
    assert np.allclose(r, almost_lossless.reflection_coefficients(theta, wavelength, glass), rtol=0, atol=1e-6)

    transmitted = plane_wave([1, 1], theta=theta).transmit(interface, glass, wavelength)
    near, far = (np.linalg.norm(transmitted.E_field(0.0, 0.0, direction * z, k)) for z in (0, 300 * nm))
    assert far < 0.2 * near


def test_H_field_with_interface():
    """The E and H fields of a cluster with an interface satisfy Faraday's law."""
    interface = miepy.interface(glass, z=50 * nm)
    sol = make_sphere_cluster(
        position=[0, 0, -200 * nm], medium=water, interface=interface, source=plane_wave([1, 1j])
    )
    point = np.array([80, -60, -400]) * nm
    H = sol.H_field(*point)
    assert np.allclose(curl(sol.E_field, point) / (1j * k), H, rtol=0, atol=1e-3 * np.abs(H).max())

    theta, phi = np.array([0.3, 1.2]), np.array([0.1, 2.0])
    assert np.allclose(sol.H_angular(theta, phi, source=True), sol.H_angular(theta, phi))


### sources


@pytest.mark.parametrize("theta", [0.3, -0.3, np.pi + 0.3, 7.0, -4.0])
def test_plane_wave_expansion_for_any_theta(theta):
    source = plane_wave([1, 0.5j], theta=theta, phi=0.2)
    p_src = source.structure([[0, 0, 0]], k, 6)[0]
    r, t, p = 80 * nm, np.array([0.4, 1.9]), np.array([0.3, -2.0])

    E = miepy.expand_E(p_src, k, miepy.vsh_mode.incident)(r, t, p)
    assert np.allclose(E, source.E_field(r, t, p, k, spherical=True), rtol=0, atol=1e-4)


@pytest.mark.parametrize("polarization", ["x", "y", "z"])
@pytest.mark.parametrize("direction", directions)
def test_plane_wave_from_string(polarization, direction):
    """The electric field points along the positive axis that was asked for, for every direction."""
    if direction[-1] == polarization:
        pytest.skip("not a transverse wave")

    source = plane_wave.from_string(polarization, direction)
    sign = -1 if direction[0] == "-" else 1
    assert np.allclose(source.E_field(0.0, 0.0, 0.0, k), [polarization == name for name in "xyz"])
    assert np.allclose(source.k_hat, [sign * (direction[-1] == name) for name in "xyz"])


def test_standing_waves_are_not_implemented():
    with pytest.raises(NotImplementedError):
        plane_wave.from_string("x", standing=True)
    with pytest.raises(NotImplementedError):
        miepy.sources.gaussian_beam(200 * nm, [1, 0], standing=True)

    # the suggested alternative
    source = plane_wave.from_string("x") + plane_wave.from_string("x", direction="-z")
    z = np.array([0, wavelength / 4])
    assert np.allclose(np.abs(source.E_field(0 * z, 0 * z, z, k)[0]), [2, 0])


@pytest.mark.parametrize("ftype", ["electric", "magnetic"])
@pytest.mark.parametrize("mode", [miepy.vsh_mode.incident, miepy.vsh_mode.outgoing])
def test_vsh_source_H_field(ftype, mode):
    """Faraday's law in the near-field, and agreement of the far-field functions with the exact fields."""
    source = miepy.sources.vsh_source(2, 1, ftype=ftype, mode=mode)
    point = np.array([80, -60, 120]) * nm
    H = source.H_field(*point, k)
    assert np.allclose(curl(lambda *x: source.E_field(*x, k), point) / (1j * k), H, rtol=0, atol=1e-3 * np.abs(H).max())

    radius, theta, phi = 1e4 / k, np.array([0.4, 1.2]), np.array([0.3, 2.0])
    for angular, field in ((source.E_angular, source.E_field), (source.H_angular, source.H_field)):
        exact = field(radius, theta, phi, k, spherical=True)[1:]
        assert np.allclose(angular(theta, phi, k, radius=radius), exact, rtol=0, atol=1e-3 * np.abs(exact).max())


def test_plane_wave_angular_fields():
    """A plane wave has no far-field, except along its direction of propagation."""
    source = plane_wave([1, 0], theta=0.2, phi=0.5)
    theta, phi = np.array([0.1, 0.2, 0.2]), np.array([0.5, 0.5, 0.6])
    assert np.array_equal(source.E_angular(theta, phi, k), [[0, np.inf, 0], [0, 0, 0]])
    assert np.array_equal(source.H_angular(theta, phi, k), [[0, 0, 0], [0, np.inf, 0]])
    assert np.array_equal(source.E_angular(0.2, 0.5, k), [np.inf, 0])
