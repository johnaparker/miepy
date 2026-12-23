#include "decomposition.hpp"
#include "validate.hpp"
#include <algorithm>
#include "math.h"

using std::complex;
namespace py = pybind11;

complex<double> trapz(const Ref<const Array>& x, const Ref<const ComplexArray>& y) {
    require(x.size() == y.size(), "trapz: x and y must have the same size");

    int n = y.size();
    complex<double> sum = 0;

    for (int i=1; i < n; i++) {
        sum += (y(i) + y(i-1))*(x(i) - x(i-1))/2.0;
    }

    return sum;
}

complex<double> trapz_2d(const Ref<const Array>& x, const Ref<const Array>& y, const Ref<const ComplexMatrix>& f) {
    require(f.rows() == x.size() && f.cols() == y.size(), "trapz_2d: f must have shape [len(x), len(y)]");

    int n = y.size();
    ComplexArray z(n);

    for (int i=0; i < n; i++) {
        z(i) = trapz(x, f.col(i));
    }

    return trapz(y, z);
}

ComplexMatrix integrate_phase(const py::array_t<double> rhat, const Ref<const vec3>& origin, double k, int rmax,
        const Ref<const Array>& theta, const Ref<const Array>& phi, const py::array_t<std::complex<double>> p0) {

    auto rhat_p = rhat.unchecked<3>();
    auto p0_p = p0.unchecked<4>();

    const int Nx = theta.size();
    const int Ny = phi.size();

    require(rmax >= 0, "integrate_phase: rmax must be non-negative");
    require(rhat_p.shape(0) == 3 && rhat_p.shape(1) == Nx && rhat_p.shape(2) == Ny,
            "integrate_phase: rhat must have shape [3, len(theta), len(phi)]");
    require(p0_p.shape(0) == 2 && p0_p.shape(1) >= rmax && p0_p.shape(2) == Nx && p0_p.shape(3) == Ny,
            "integrate_phase: p0 must have shape [2, rmax, len(theta), len(phi)]");

    ComplexMatrix p(2, rmax);

    ComplexMatrix exp_phase(Nx, Ny);
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            double phase = -k*(rhat_p(0,i,j)*origin(0) + rhat_p(1,i,j)*origin(1) + rhat_p(2,i,j)*origin(2));
            exp_phase(i,j) = exp(complex<double>(0,phase));
        }
    }

    ComplexMatrix M(Nx, Ny);
    for (int i = 0; i < rmax; i++) {
        for (int a = 0; a < Nx; a++) {
            for (int b = 0; b < Ny; b++) {
                M(a,b) = p0_p(0,i,a,b)*exp_phase(a,b);
            }
        }
        p(0,i) = trapz_2d(theta, phi, M);

        for (int a = 0; a < Nx; a++) {
            for (int b = 0; b < Ny; b++) {
                M(a,b) = p0_p(1,i,a,b)*exp_phase(a,b);
            }
        }
        p(1,i) = trapz_2d(theta, phi, M);
    }

    return p;
}

using dtype = std::complex<double>;
using arr_in = pybind11::array_t<double>;
using arr_out = pybind11::array_t<dtype>;
// index i of the grid cell [x_i, x_{i+1}] that contains x, or -1 if x is outside of the grid (or nan)
template <typename Grid>
static int grid_cell(const Grid& grid, double x) {
    const int n = grid.shape(0);
    if (!(x >= grid(0) && x <= grid(n-1)))
        return -1;

    int low = 0;
    int high = n - 1;
    while (high - low > 1) {
        int mid = (low + high)/2;
        if (grid(mid) <= x)
            low = mid;
        else
            high = mid;
    }

    return low;
}

arr_out grid_interpolate(const std::array<arr_in,2> grid, const arr_out data, const arr_in pts, dtype fill_value) {
    auto x_p = grid[0].unchecked<1>();
    auto y_p = grid[1].unchecked<1>();
    auto data_p = data.unchecked<3>();
    auto pts_p = pts.unchecked<2>();

    for (const auto& axis : {x_p, y_p}) {
        require(axis.shape(0) >= 2, "grid_interpolate: each grid axis must have at least 2 points");
        for (int i = 1; i < axis.shape(0); i++)
            require(axis(i) > axis(i-1), "grid_interpolate: grid axes must be strictly increasing");
    }
    require(data_p.shape(0) == x_p.shape(0) && data_p.shape(1) == y_p.shape(0),
            "grid_interpolate: data must have shape [len(x), len(y), ...]");
    require(pts_p.shape(1) == 2, "grid_interpolate: pts must have shape [N, 2]");

    int Npts = pts_p.shape(0);
    int ndim_out = data.shape(2);
    auto result = arr_out({Npts, ndim_out});
    auto result_p = result.mutable_unchecked<2>();

    for (int i = 0; i < Npts; i++) {
        int x1 = grid_cell(x_p, pts_p(i,0));
        int y1 = grid_cell(y_p, pts_p(i,1));

        if (x1 < 0 || y1 < 0) {
            for (int j = 0; j < ndim_out; j++) {
                result_p(i,j) = fill_value;
            }
        }
        else {
            int x2 = x1 + 1;
            int y2 = y1 + 1;
            double wx = (pts_p(i,0) - x_p(x1))/(x_p(x2) - x_p(x1));
            double wy = (pts_p(i,1) - y_p(y1))/(y_p(y2) - y_p(y1));

            for (int j = 0; j < ndim_out; j++) {
                result_p(i,j) = data_p(x1, y1, j)*(1 - wx)*(1 - wy)
                              + data_p(x2, y2, j)*wx*wy
                              + data_p(x1, y2, j)*(1 - wx)*wy
                              + data_p(x2, y1, j)*wx*(1 - wy);
            }
        }
    }

    return result;
}
