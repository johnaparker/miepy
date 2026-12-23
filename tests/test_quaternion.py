"""Tests for miepy.quaternion and the rotation of VSH coefficients."""

import copy
import pickle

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


def test_rotation_matrix_round_trip():
    q = random_quaternions(20)
    R = quat.as_rotation_matrix(q)
    identity, half_turn = np.identity(3), np.diag([-1, -1, 1])

    assert np.allclose(quat.as_rotation_matrix(quat.from_rotation_matrix(R)), R)
    assert np.allclose(quat.as_rotation_matrix(quat.from_rotation_matrix(2 * R)), R), "matrices need not be orthogonal"
    assert np.allclose(quat.from_rotation_matrix(identity).components, [1, 0, 0, 0])
    assert np.allclose(np.abs(quat.from_rotation_matrix(half_turn).components), [0, 0, 0, 1])


def test_rotate_vectors():
    q, v = random_quaternions(5), np.random.default_rng(1).normal(size=(4, 3))
    rotated = quat.rotate_vectors(q, v)

    assert rotated.shape == (5, 4, 3)
    assert np.allclose(rotated[1, 2], (q[1] * quat.quaternion(*v[2]) * q[1].inverse()).vec)
    assert np.allclose(quat.rotate_vectors(q, v.T, axis=0), np.swapaxes(rotated, 1, 2))
    assert quat.rotate_vectors(q[0], v[0]).shape == (3,)


def test_constructor_arguments():
    """The number of arguments has the same meaning as in numpy-quaternion."""
    assert quat.quaternion(1, 2, 3, 4).components.tolist() == [1, 2, 3, 4]
    assert quat.quaternion(1, 2, 3).components.tolist() == [0, 1, 2, 3]
    assert quat.quaternion(5).components.tolist() == [5, 0, 0, 0]
    assert quat.quaternion().components.tolist() == [0, 0, 0, 0]
    assert quat.quaternion(quat.x) == quat.x

    for args in [(1, 2), (1, 2, 3, 4, 5), ([1, 2, 3, 4],), (np.arange(4),)]:
        with pytest.raises(TypeError):
            quat.quaternion(*args)


def test_arithmetic():
    q1, q2 = quat.quaternion(1, 2, 3, 4), quat.quaternion(0.5, 0, -1, 2)

    assert q1 + q2 == quat.quaternion(1.5, 2, 2, 6)
    assert q1 - q2 == quat.quaternion(0.5, 2, 4, 2)
    assert q1 + 1 == 1 + q1 == quat.quaternion(2, 2, 3, 4)
    assert 1 - q1 == quat.quaternion(0, -2, -3, -4)
    assert np.allclose((q1 * (1 / q1)).components, [1, 0, 0, 0])
    assert np.allclose((q1 / q2 * q2).components, q1.components)

    q = random_quaternions(3)
    assert np.allclose((q + np.arange(3.0)).w, q.w + np.arange(3))
    assert np.allclose((np.arange(3.0) + q).components, (q + np.arange(3.0)).components)


def test_constants_are_read_only():
    for constant in (quat.zero, quat.one, quat.x, quat.y, quat.z):
        with pytest.raises(ValueError):
            constant.components[0] = 2


def test_unsupported_features_point_to_numpy_quaternion():
    with pytest.raises(AttributeError, match="install numpy-quaternion"):
        quat.slerp  # noqa: B018
    with pytest.raises(AttributeError, match="install numpy-quaternion"):
        quat.one.angle()
    assert copy.deepcopy(quat.x) == pickle.loads(pickle.dumps(quat.x)) == quat.x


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


def test_matches_numpy_quaternion():
    npq = pytest.importorskip("quaternion")
    c1, c2 = (random_quaternions(6, seed=seed).components for seed in (0, 1))
    v = np.random.default_rng(2).normal(size=(4, 3))
    p1, p2, q1, q2 = npq.as_quat_array(c1), npq.as_quat_array(c2), quat.as_quat_array(c1), quat.as_quat_array(c2)

    for f in (
        lambda a, b: a + b,
        lambda a, b: a - b,
        lambda a, b: a * b,
        lambda a, b: a / b,
        lambda a, b: 1 / a,  # noqa: ARG005
        lambda a, b: 1 - a,  # noqa: ARG005
        lambda a, b: a + 2,  # noqa: ARG005
    ):
        assert np.allclose(quat.as_float_array(f(q1, q2)), npq.as_float_array(f(p1, p2)))

    R = npq.as_rotation_matrix(p1)
    c = npq.as_float_array(npq.from_rotation_matrix(R))
    assert np.allclose(quat.from_rotation_matrix(R).components, np.where(c[:, :1] < 0, -c, c))
    assert np.allclose(quat.rotate_vectors(q1, v), npq.rotate_vectors(p1, v))
    assert np.allclose(quat.rotate_vectors(q1, v.T, axis=0), npq.rotate_vectors(p1, v.T, axis=0))
    assert np.array_equal(quat.quaternion(1, 2, 3).components, npq.quaternion(1, 2, 3).components)
