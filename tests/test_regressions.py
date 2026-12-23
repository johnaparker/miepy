"""Regression tests for previously reported or discovered bugs."""

import numpy as np
import pytest

import miepy

nm = 1e-9
wavelength = 600 * nm
k = 2 * np.pi / wavelength
Ag = miepy.materials.Ag()
source = miepy.sources.plane_wave([1, 0])
positions = np.array([[0, 0, 0], [300 * nm, 0, 0]])


def make_sphere_cluster(**kwargs):
    args = dict(position=positions, radius=75 * nm, material=Ag, source=source, wavelength=wavelength, lmax=2)
    return miepy.sphere_cluster(**{**args, **kwargs})


def make_cluster(**kwargs):
    particles = [miepy.sphere(p, 75 * nm, Ag) for p in positions]
    return miepy.cluster(**{**dict(particles=particles, source=source, wavelength=wavelength, lmax=2), **kwargs})


@pytest.mark.parametrize("offset", [[0, 0, 200 * nm], [400 * nm, 100 * nm, -50 * nm]])
def test_off_center_sphere_cluster_particle(offset):
    """The T-matrix of a rigid cluster must be expanded around the particle's position."""
    pos = np.array([[-80 * nm, 0, 0], [80 * nm, 0, 0]]) + offset
    kwargs = dict(source=source, wavelength=wavelength)
    particle = miepy.sphere_cluster_particle(pos, 60 * nm, Ag, lmax=4)
    C1 = miepy.cluster(particles=particle, lmax=4, **kwargs).cross_sections()
    C2 = miepy.sphere_cluster(position=pos, radius=60 * nm, material=Ag, lmax=4, **kwargs).cross_sections()

    assert np.allclose(C1, C2, rtol=5e-3, atol=0)


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_fields_from_particle_do_not_modify_solution(make):
    sol = make()
    p_inc = sol.p_inc.copy()
    sol.E_field_from_particle(0, 200 * nm, 0.0, 0.0, source=False)
    sol.H_field_from_particle(0, 200 * nm, 0.0, 0.0, source=False)

    assert np.array_equal(p_inc, sol.p_inc)


@pytest.mark.parametrize("make", [make_cluster, make_sphere_cluster])
def test_array_origin(make):
    assert np.array_equal(make(origin=np.array([0, 0, 50 * nm])).origin, [0, 0, 50 * nm])


def test_cluster_update_moves_particles():
    sol = make_cluster()
    new_positions = 2 * positions
    sol.update(position=new_positions)

    assert np.array_equal([p.position for p in sol.particles], new_positions)
    assert np.allclose(sol.cross_sections(), make_sphere_cluster(position=new_positions).cross_sections())


def test_particle_does_not_alias_input_position():
    pos = np.zeros(3)
    miepy.sphere(pos, 75 * nm, Ag).position = [1, 1, 1]
    assert np.array_equal(pos, np.zeros(3))


def test_cluster_coefficients_reduced_lmax():
    sol = make_sphere_cluster()
    p_full = miepy.cluster_coefficients(sol.position, sol.p_scat, k, origin=np.zeros(3), lmax=2)
    p_reduced = miepy.cluster_coefficients(sol.position, sol.p_scat, k, origin=np.zeros(3), lmax=1)
    assert np.allclose(p_reduced, p_full[:, :3])


def test_dft_beam_multiple_wavelengths():
    """The angular spectrum must be recomputed when the wavenumber changes."""
    width = 400 * nm

    def make():
        return miepy.sources.scalar_dft_beam(
            lambda x, y: np.exp(-(x**2 + y**2) / width**2), [1, 0], xmax=1200 * nm, sampling=30
        )

    theta, phi = np.array([0.3]), np.array([0.2])
    reused = make()
    reused.angular_spectrum(theta, phi, k)
    assert np.allclose(reused.angular_spectrum(theta, phi, 1.5 * k), make().angular_spectrum(theta, phi, 1.5 * k))
    assert "dft_beam" in repr(reused)


def test_plane_wave_spherical_components():
    r, theta, phi = 500 * nm, np.array([0.4, 1.2]), np.array([0.3, 2.0])
    xyz = miepy.coordinates.sph_to_cart(r, theta, phi)

    for field in (source.E_field, source.H_field):
        expected = miepy.coordinates.vec_cart_to_sph(field(*xyz, k), theta, phi)
        assert np.allclose(field(r, theta, phi, k, spherical=True), expected)


def test_point_dipole_angular_fields():
    dipole = miepy.sources.point_dipole([0, 0, 0], direction=[1, 0, 0])
    r, theta, phi = 1e4 / k, np.array([0.4, 1.2]), np.array([0.3, 2.0])

    for angular, field in ((dipole.E_angular, dipole.E_field), (dipole.H_angular, dipole.H_field)):
        exact = field(r, theta, phi, k, spherical=True)[1:]
        assert np.allclose(angular(theta, phi, k, radius=r), exact, rtol=1e-3, atol=1e-3 * np.abs(exact).max())


def test_sphere_cluster_angular_fields_with_source():
    theta, phi = np.array([0.3]), np.array([0.2])
    E1 = make_sphere_cluster().E_angular(theta, phi, radius=1, source=True)
    E2 = make_cluster().E_angular(theta, phi, radius=1, source=True)
    assert np.allclose(E1, E2)


@pytest.mark.parametrize("axis, name", list(enumerate(["x", "y", "z"])))
def test_translation_symmetries(axis, name):
    pos = np.array(getattr(miepy.symmetry, f"{name}_translation_1d")(2.0).generate(4))
    assert sorted(pos[axis]) == [-4, -2, 2, 4]
    assert not np.delete(pos, axis, axis=0).any()


def test_integral_project_source():
    p = miepy.vsh.integral_project_source(source, k, lmax=2, sampling=60)
    assert np.allclose(p, source.structure([[0, 0, 0]], k, 2)[0], atol=2e-2)


def test_conducting_sphere_interior():
    sphere = miepy.single_mie_sphere(50 * nm, miepy.materials.metal(), wavelength, lmax=2)
    assert not np.any(sphere.solve_interior())


def test_material_info_by_author(capsys):
    miepy.material_functions.material_info_by_author("Si", 300 * nm, 900 * nm)
    assert "Green-2008" in capsys.readouterr().out


def test_drude_lorentz():
    """Reduces to the Drude model, eps = 1 - wp^2/(w^2 + i*w*gam), for a pole at zero frequency."""
    mat = miepy.material_functions.create.drude_lorentz(wp=9.0, sig=[1.0], f=[0.0], gam=[0.05])
    w = miepy.material_functions.create.wavelength_to_energy(wavelength)
    assert np.allclose(mat.eps(wavelength), 1 - 81 / (w**2 + 0.05j * w))
    assert mat.mu(wavelength) == 1


def test_particle_reprs():
    core_shell = miepy.core_shell([0, 0, 0], 50 * nm, 20 * nm, Ag, Ag)
    ellipsoid = miepy.ellipsoid([0, 0, 0], 10 * nm, 20 * nm, 30 * nm, Ag)
    assert "core_radius = 5.00e-08" in repr(core_shell)
    assert "rz = 3.00e-08" in repr(ellipsoid)


def test_cylinder_uses_Nint():
    assert miepy.cylinder([0, 0, 0], 50 * nm, 50 * nm, Ag, Nint=120).Nint == 120
