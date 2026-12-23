"""Quaternions for representing rotations.

A small NumPy-only implementation of the parts of the numpy-quaternion API that MiePy exposes as
`miepy.quaternion`. Conventions match that package: components are ordered (w, x, y, z), rotations are active,
and spherical coordinates (theta, phi) correspond to exp(phi*z/2) * exp(theta*y/2). Quaternions created with
the numpy-quaternion package are accepted anywhere a quaternion is expected, so that package can be installed and
used directly for anything not covered here (powers, exponentials, interpolation, ...).
"""

import numpy as np

__all__ = [
    "quaternion",
    "zero",
    "one",
    "x",
    "y",
    "z",
    "as_quat_array",
    "as_float_array",
    "from_float_array",
    "from_spherical_coords",
    "as_spherical_coords",
    "from_euler_angles",
    "as_euler_angles",
    "from_rotation_vector",
    "as_rotation_vector",
    "as_rotation_matrix",
    "from_rotation_matrix",
    "rotate_vectors",
]

_UNSUPPORTED = (
    "miepy.quaternion implements only part of the numpy-quaternion API. For the rest, install numpy-quaternion and "
    "use it directly ('import quaternion'); MiePy accepts its quaternions."
)


def __getattr__(name):
    """Explain where to find the parts of numpy-quaternion that are not implemented."""
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'. {_UNSUPPORTED}")


class quaternion:
    """A quaternion, or an array of quaternions."""

    # make ndarray defer to the operators defined here
    __array_ufunc__ = None

    def __init__(self, *args):
        """Create a quaternion w + x*i + y*j + z*k. Array components are broadcast to an array of quaternions.

        As in numpy-quaternion, the arguments can be
            (w, x, y, z)   all components
            (x, y, z)      a pure vector quaternion (w = 0)
            (w)            a scalar, or an existing quaternion to copy
            ()             zero
        """
        if len(args) == 4:
            components = args
        elif len(args) == 3:
            components = (0.0, *args)
        elif len(args) == 1 and np.ndim(args[0]) == 0 and _is_number(args[0]):
            components = (args[0], 0.0, 0.0, 0.0)
        elif len(args) == 1 and not isinstance(args[0], (list, tuple)):
            self.components = np.array(as_float_array(args[0]))
            return
        elif len(args) == 0:
            components = (0.0, 0.0, 0.0, 0.0)
        else:
            raise TypeError(
                "quaternion takes zero, one, three or four components, or a single quaternion "
                "(use from_float_array to convert an array)"
            )

        self.components = np.stack(np.broadcast_arrays(*(np.asarray(c, dtype=float) for c in components)), axis=-1)

    def __getattr__(self, name):
        """Explain where to find the parts of numpy-quaternion that are not implemented."""
        message = f"'{type(self).__name__}' object has no attribute '{name}'"
        raise AttributeError(message if name.startswith("_") else f"{message}. {_UNSUPPORTED}")

    @property
    def w(self):
        """Scalar component."""
        return self.components[..., 0]

    @property
    def x(self):
        """First vector component."""
        return self.components[..., 1]

    @property
    def y(self):
        """Second vector component."""
        return self.components[..., 2]

    @property
    def z(self):
        """Third vector component."""
        return self.components[..., 3]

    @property
    def vec(self):
        """Vector components (x, y, z)."""
        return self.components[..., 1:]

    real = w
    imag = vec

    @property
    def shape(self):
        """Shape of the array of quaternions; () for a single quaternion."""
        return self.components.shape[:-1]

    @property
    def ndim(self):
        """Number of dimensions of the array of quaternions; 0 for a single quaternion."""
        return self.components.ndim - 1

    def norm(self):
        """Return the Cayley norm (the sum of the squared components)."""
        return np.sum(self.components**2, axis=-1)

    def abs(self):
        """Return the absolute value."""
        return np.sqrt(self.norm())

    def normalized(self):
        """Return the unit quaternion."""
        return from_float_array(self.components / self.abs()[..., np.newaxis])

    def conjugate(self):
        """Return the conjugate."""
        return from_float_array(self.components * [1, -1, -1, -1])

    conj = conjugate

    def inverse(self):
        """Return the multiplicative inverse."""
        return from_float_array(self.components * [1, -1, -1, -1] / self.norm()[..., np.newaxis])

    reciprocal = inverse

    __abs__ = abs

    def __neg__(self):
        return from_float_array(-self.components)

    def __add__(self, other):
        return from_float_array(self.components + _as_components(other))

    __radd__ = __add__

    def __sub__(self, other):
        return from_float_array(self.components - _as_components(other))

    def __rsub__(self, other):
        return from_float_array(_as_components(other) - self.components)

    def __mul__(self, other):
        if _is_number(other):
            return from_float_array(self.components * np.asarray(other, dtype=float)[..., np.newaxis])

        w1, x1, y1, z1 = np.moveaxis(self.components, -1, 0)
        w2, x2, y2, z2 = np.moveaxis(as_float_array(other), -1, 0)

        return quaternion(
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        )

    def __rmul__(self, other):
        if _is_number(other):
            return self * other
        return as_quat_array(other) * self

    def __truediv__(self, other):
        if _is_number(other):
            return self * (1 / np.asarray(other, dtype=float))
        return self * as_quat_array(other).inverse()

    def __rtruediv__(self, other):
        return other * self.inverse()

    def __eq__(self, other):
        try:
            result = np.all(self.components == as_float_array(other), axis=-1)
        except TypeError:
            return NotImplemented
        return bool(result) if np.ndim(result) == 0 else result

    def __ne__(self, other):
        result = self.__eq__(other)
        return result if result is NotImplemented else np.logical_not(result)

    __hash__ = None

    def __len__(self):
        if self.ndim == 0:
            raise TypeError("a single quaternion has no length")
        return self.shape[0]

    def __getitem__(self, index):
        if self.ndim == 0:
            raise TypeError("a single quaternion is not subscriptable")
        index = index if isinstance(index, tuple) else (index,)
        if Ellipsis not in index:
            index += (Ellipsis,)
        return from_float_array(self.components[(*index, slice(None))])

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __repr__(self):
        if self.ndim == 0:
            return "quaternion({:.15g}, {:.15g}, {:.15g}, {:.15g})".format(*self.components)
        return f"quaternion array of shape {self.shape}:\n{self.components}"


def _is_number(value):
    """Return True for a real scalar or numeric array, as opposed to quaternions."""
    return isinstance(value, (int, float, np.number)) or (isinstance(value, np.ndarray) and value.dtype.kind in "iuf")


def _as_components(value):
    """Return the components of quaternions, or of real numbers as quaternions with a zero vector part."""
    if _is_number(value):
        return np.multiply.outer(np.asarray(value, dtype=float), [1.0, 0.0, 0.0, 0.0])
    return as_float_array(value)


def as_float_array(q):
    """Return the components of quaternions as a float array of shape q.shape + (4,)."""
    if isinstance(q, quaternion):
        return q.components
    if isinstance(q, np.ndarray) and q.dtype.name == "quaternion":  # numpy-quaternion array
        return np.ascontiguousarray(q).view(float).reshape(q.shape + (4,))
    if hasattr(q, "components"):  # numpy-quaternion scalar
        return np.asarray(q.components, dtype=float)
    if isinstance(q, (list, tuple)) or (isinstance(q, np.ndarray) and q.dtype == object and q.ndim > 0):
        return np.array([as_float_array(value) for value in q])

    raise TypeError(f"expected a quaternion, not an object of type '{type(q).__name__}'")


def from_float_array(a):
    """Create quaternions from a float array of shape [...,4]."""
    a = np.array(a, dtype=float)
    if a.ndim == 0 or a.shape[-1] != 4:
        raise ValueError(f"the last dimension must have size 4 to represent quaternions, not shape {a.shape}")

    q = quaternion.__new__(quaternion)
    q.components = a
    return q


def as_quat_array(a):
    """Create quaternions from quaternions, or a float array of shape [...,4]."""
    try:
        return from_float_array(as_float_array(a))
    except TypeError:
        return from_float_array(a)


def from_spherical_coords(theta_phi, phi=None):
    """Return the quaternions that rotate the z-axis to the spherical coordinates (theta, phi).

    Arguments:
        theta_phi    theta coordinates, or an array of (theta, phi) with shape [...,2] if phi is not given
        phi          phi coordinates
    """
    if phi is None:
        theta, phi = np.moveaxis(np.asarray(theta_phi, dtype=float), -1, 0)
    else:
        theta, phi = np.asarray(theta_phi, dtype=float), np.asarray(phi, dtype=float)

    return from_euler_angles(phi, theta, 0.0)


def as_spherical_coords(q):
    """Return the spherical coordinates (theta, phi) that the z-axis is rotated to, with shape q.shape + (2,)."""
    return as_euler_angles(q)[..., 1::-1]


def from_euler_angles(alpha, beta, gamma):
    """Return the quaternions for the z-y-z Euler angles exp(alpha*z/2) * exp(beta*y/2) * exp(gamma*z/2)."""
    alpha, beta, gamma = (np.asarray(angle, dtype=float) for angle in (alpha, beta, gamma))

    return quaternion(
        np.cos(beta / 2) * np.cos((alpha + gamma) / 2),
        -np.sin(beta / 2) * np.sin((alpha - gamma) / 2),
        np.sin(beta / 2) * np.cos((alpha - gamma) / 2),
        np.cos(beta / 2) * np.sin((alpha + gamma) / 2),
    )


def as_euler_angles(q):
    """Return the z-y-z Euler angles (alpha, beta, gamma) of quaternions, with shape q.shape + (3,)."""
    w, x, y, z = np.moveaxis(as_float_array(q), -1, 0)
    half_sum = np.arctan2(z, w)
    half_difference = np.arctan2(-x, y)
    beta = 2 * np.arctan2(np.hypot(x, y), np.hypot(w, z))

    return np.stack([half_sum + half_difference, beta, half_sum - half_difference], axis=-1)


def from_rotation_vector(rot):
    """Return the quaternions for rotation vectors of shape [...,3] (rotation axis scaled by the angle)."""
    rot = np.asarray(rot, dtype=float)
    angle = np.linalg.norm(rot, axis=-1, keepdims=True)
    vec = rot / 2 * np.sinc(angle / (2 * np.pi))

    return from_float_array(np.concatenate([np.cos(angle / 2), vec], axis=-1))


def as_rotation_vector(q):
    """Return the rotation vectors (rotation axis scaled by the angle) of quaternions, with shape q.shape + (3,)."""
    c = as_float_array(q)
    norm = np.linalg.norm(c[..., 1:], axis=-1, keepdims=True)
    angle = 2 * np.arctan2(norm, c[..., :1])

    return c[..., 1:] * np.divide(angle, norm, out=np.zeros_like(norm), where=norm != 0)


def as_rotation_matrix(q):
    """Return the 3x3 rotation matrices of (not necessarily unit) quaternions, with shape q.shape + (3, 3)."""
    c = as_float_array(q)
    norm = np.sum(c**2, axis=-1)
    if np.any(norm == 0):
        raise ZeroDivisionError("cannot convert a quaternion of norm 0 to a rotation matrix")
    w, x, y, z = np.moveaxis(c, -1, 0)

    R = np.array(
        [
            [w**2 + x**2 - y**2 - z**2, 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), w**2 - x**2 + y**2 - z**2, 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), w**2 - x**2 - y**2 + z**2],
        ]
    )
    return np.moveaxis(R / norm, (0, 1), (-2, -1))


def from_rotation_matrix(rot):
    """Return the unit quaternions for rotation matrices of shape [...,3,3].

    If a matrix is not orthogonal, the closest rotation is used (Bar-Itzhack, J. Guidance 23, 1085 (2000)).
    The sign, which does not affect the rotation, is chosen such that w >= 0.
    """
    R = np.moveaxis(np.asarray(rot, dtype=float), (-2, -1), (0, 1))
    if R.shape[:2] != (3, 3):
        raise ValueError(f"rotation matrices must have shape [...,3,3], not {np.shape(rot)}")

    # the quaternion (w, x, y, z) is the eigenvector of K with the largest eigenvalue
    K = np.array(
        [
            [R[0, 0] + R[1, 1] + R[2, 2], R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]],
            [R[2, 1] - R[1, 2], R[0, 0] - R[1, 1] - R[2, 2], R[0, 1] + R[1, 0], R[0, 2] + R[2, 0]],
            [R[0, 2] - R[2, 0], R[0, 1] + R[1, 0], R[1, 1] - R[0, 0] - R[2, 2], R[1, 2] + R[2, 1]],
            [R[1, 0] - R[0, 1], R[0, 2] + R[2, 0], R[1, 2] + R[2, 1], R[2, 2] - R[0, 0] - R[1, 1]],
        ]
    )
    _, vectors = np.linalg.eigh(np.moveaxis(K, (0, 1), (-2, -1)))
    c = vectors[..., -1]

    return from_float_array(np.where(c[..., :1] < 0, -c, c))


def rotate_vectors(q, v, axis=-1):
    """Rotate every vector in v by every quaternion in q.

    Arguments:
        q       quaternions
        v       array of vectors
        axis    axis of v, of length 3, that holds the vector components (default: last)

    Returns:
        Rotated vectors with shape q.shape + v.shape
    """
    v = np.asarray(v, dtype=float)
    if v.ndim == 0 or v.shape[axis] != 3:
        raise ValueError(f"axis {axis} of the vectors must have length 3, but their shape is {v.shape}")

    R = as_rotation_matrix(q)
    q_ndim = R.ndim - 2
    return np.moveaxis(np.tensordot(R, v, axes=(-1, axis)), q_ndim, q_ndim + axis % v.ndim)


zero = quaternion(0, 0, 0, 0)
one = quaternion(1, 0, 0, 0)
x = quaternion(0, 1, 0, 0)
y = quaternion(0, 0, 1, 0)
z = quaternion(0, 0, 0, 1)

# these are shared (e.g. as the default orientation of every particle), so protect them from in-place edits
for _constant in (zero, one, x, y, z):
    _constant.components.setflags(write=False)
