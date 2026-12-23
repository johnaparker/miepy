"""Tests for miepy.quaternion and the rotation of VSH coefficients."""

import numpy as np
import pytest

import miepy
from miepy.vsh.vsh_rotation import wigner_D

quat = miepy.quaternion

REFERENCE_QUATERNION = [0.1865168763949313, -0.19597346002732666, 0.950047103190218, 0.15561606441711276]
REFERENCE_D2_ROW = [
    (-0.003258036556949053-0.0012274316979269439j),
    (-0.01830632304240417-0.020931169797085373j),
    (-0.030568819739291982-0.13252390568881137j),
    (0.11623151671024126-0.4279574570719956j),
    (0.6081558609349278-0.6435889241027604j),
]


def random_quaternions(N, seed=0):
    return quat.from_float_array(np.random.default_rng(seed).normal(size=(N, 4))).normalized()


def test_rotation_matrix_is_homomorphism():
    q1, q2 = random_quaternions(20), random_quaternions(20, seed=1)
    R1, R2, R12 = (quat.as_rotation_matrix(q) for q in (q1, q2, q1 * q2))

    assert np.allclose(R12, R1 @ R2)
    assert np.allclose(R1 @ np.swapaxes(R1, -1, -2), np.identity(3))
    assert np.allclose(quat.as_rotation_matrix(q1.inverse()), np.swapaxes(R1, -1, -2))
    assert np.allclose(quat.as_rotation_matrix(3 * q1), R1), "quaternions need not be normalized"


def test_spherical_coords_rotate_z_axis():
    theta, phi = np.linspace(0.1, 3, 7), np.linspace(-3, 3, 7)
    q = quat.from_spherical_coords(theta, phi)
    r_hat, *_ = miepy.coordinates.sph_basis_vectors(theta, phi)

    assert np.allclose(quat.as_rotation_matrix(q)[..., 2], r_hat.T)
    assert np.allclose(quat.as_spherical_coords(q), np.array([theta, phi]).T)


def test_rotation_vector_round_trip():
    rot = np.array([[0, 0, 0], [0, 0, 1], [0.1, -2, 0.4], [1e-9, 0, 0]])
    assert np.allclose(quat.as_rotation_vector(quat.from_rotation_vector(rot)), rot, atol=1e-15)

    expected = [[np.cos(0.3), -np.sin(0.3), 0], [np.sin(0.3), np.cos(0.3), 0], [0, 0, 1]]
    assert np.allclose(quat.as_rotation_matrix(quat.from_rotation_vector([0, 0, 0.3])), expected)


def test_quaternion_container_behavior():
    q = random_quaternions(5)

    assert len(q) == 5
    assert q[2].shape == ()
    assert q[1:3].shape == (2,)
    assert [bool(p == q[i]) for i, p in enumerate(q)] == [True] * 5
    assert quat.one == quat.quaternion(1, 0, 0, 0)
    assert quat.one != quat.x
    assert quat.x * quat.y == quat.z
    assert quat.one != None  # noqa: E711


@pytest.mark.parametrize("n", [1, 2, 5, 40])
def test_wigner_D_is_unitary_homomorphism(n):
    q1, q2 = random_quaternions(2)
    D1, D2 = wigner_D(n, q1), wigner_D(n, q2)

    assert np.allclose(D1 @ D1.conj().T, np.identity(2 * n + 1), atol=1e-12)
    # exp(+i*m*alpha) convention: the conjugate is the usual representation of rotations
    assert np.allclose(wigner_D(n, q1 * q2), D1 @ D2, atol=1e-12)


def test_wigner_D_reference_values():
    """Values computed with spherical.wigner_D (spherical 1.0, used up to MiePy 1.1)."""
    D = wigner_D(2, quat.quaternion(*REFERENCE_QUATERNION))
    assert np.allclose(D[0], REFERENCE_D2_ROW, atol=1e-14)


def test_numpy_quaternion_interoperability():
    npq = pytest.importorskip("quaternion")
    q = npq.from_spherical_coords(0.3, 0.4)
    q_array = npq.as_quat_array(random_quaternions(4).components)

    assert np.allclose(quat.as_rotation_matrix(q), npq.as_rotation_matrix(q))
    assert np.allclose(quat.as_rotation_matrix(q_array), npq.as_rotation_matrix(q_array))
    assert np.allclose(wigner_D(3, q), wigner_D(3, quat.from_spherical_coords(0.3, 0.4)))
