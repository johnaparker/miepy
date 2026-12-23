"""VSH rotation functions."""

from functools import lru_cache

import numpy as np

import miepy


@lru_cache(maxsize=64)
def _jy_eigenvectors(n):
    """Return the eigenvectors of the angular momentum operator Jy, ordered by eigenvalue m = -n, ..., n."""
    m = np.arange(-n, n)
    raising = np.diag(np.sqrt(n * (n + 1) - m * (m + 1)), k=-1)
    _, vectors = np.linalg.eigh((raising - raising.T) / 2j)

    return vectors


def wigner_D(n, quat):
    """Wigner D-matrix for a given multipole order, D[m',m] = exp(i*m'*alpha) * d[m',m](beta) * exp(i*m*gamma).

    The small d-matrix is evaluated from the spectral decomposition of Jy, which (unlike the explicit factorial
    sum) does not lose precision for large n.

    Arguments:
        n       multipole order
        quat    quaternion representing the rotation

    Returns:
        D[2n+1,2n+1]
    """
    alpha, beta, gamma = miepy.quaternion.as_euler_angles(quat)
    m = np.arange(-n, n + 1)
    V = _jy_eigenvectors(n)
    d = np.real((V * np.exp(-1j * beta * m)) @ V.conj().T)

    return np.exp(1j * alpha * m)[:, np.newaxis] * d * np.exp(1j * gamma * m)


def vsh_rotation_matrix(n, quat):
    """Rotation matrix for a given multipole order.

    Arguments:
        n       multipole order
        quat    quaternion representing the rotation

    Returns:
        Rotation matrix R[2n+1,2n+1], such that p' = R*p
    """
    m = np.arange(-n, n + 1)
    R = wigner_D(n, quat) * np.power(-1.0, np.subtract.outer(m, m))

    return np.conj(R)


def rotate_expansion_coefficients(p_exp, quat):
    """Rotate a set of expansion coefficients to a new reference frame.

    Arguments:
        p_exp[2,rmax]   expansion coefficients
        quat            quaternion representing the rotation

    Returns:
        The rotated expansion coefficients, p_rot[2,rmax]
    """
    p_rot = np.empty_like(p_exp)
    rmax = p_exp.shape[-1]
    lmax = miepy.vsh.rmax_to_lmax(rmax)

    for n in range(1, lmax + 1):
        R = vsh_rotation_matrix(n, quat)
        rmax = miepy.vsh.lmax_to_rmax(n)
        idx = np.s_[rmax - (2 * n + 1) : rmax]

        if p_rot.ndim == 3:
            p_rot[..., idx] = np.einsum("ab,Npb->Npa", R, p_exp[..., idx])
        else:
            p_rot[:, idx] = np.einsum("ab,pb->pa", R, p_exp[:, idx])

    return p_rot
