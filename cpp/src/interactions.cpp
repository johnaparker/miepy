#define NOMINMAX
#include "interactions.hpp"
#include "indices.hpp"
#include "validate.hpp"
#include "vsh_translation.hpp"
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/LU>
#include <cmath>
#include <omp.h>

using std::complex;
using namespace std::complex_literals;

using Eigen::Vector3d;

// Forward declaration for Eigen traits
class ParallelDenseMatrix;

namespace Eigen {
namespace internal {
  template<>
  struct traits<ParallelDenseMatrix> : public traits<ComplexMatrix> {};
}
}

// Wrapper that holds a reference to a ComplexMatrix and provides
// OpenMP-parallel GEMV for Eigen's iterative solvers.
class ParallelDenseMatrix : public Eigen::EigenBase<ParallelDenseMatrix> {
public:
  typedef std::complex<double> Scalar;
  typedef double RealScalar;
  typedef int StorageIndex;

  enum {
    ColsAtCompileTime = Eigen::Dynamic,
    MaxColsAtCompileTime = Eigen::Dynamic,
    IsRowMajor = false
  };

  explicit ParallelDenseMatrix(const ComplexMatrix& mat) : m_mat(mat) {}

  Eigen::Index rows() const { return m_mat.rows(); }
  Eigen::Index cols() const { return m_mat.cols(); }

  // Allow Eigen's solver to access the underlying matrix for preconditioning
  const ComplexMatrix& matrix() const { return m_mat; }

  // Required for Eigen::BiCGSTAB to compute residual norms
  template<typename Rhs>
  Eigen::Product<ParallelDenseMatrix, Rhs, Eigen::AliasFreeProduct>
  operator*(const Eigen::MatrixBase<Rhs>& x) const {
    return Eigen::Product<ParallelDenseMatrix, Rhs, Eigen::AliasFreeProduct>(*this, x.derived());
  }

private:
  const ComplexMatrix& m_mat;
};

// Specialize Eigen's product implementation for ParallelDenseMatrix * DenseVector
namespace Eigen {
namespace internal {

  template<typename Rhs>
  struct generic_product_impl<ParallelDenseMatrix, Rhs, DenseShape, DenseShape, GemvProduct>
    : generic_product_impl_base<ParallelDenseMatrix, Rhs,
        generic_product_impl<ParallelDenseMatrix, Rhs, DenseShape, DenseShape, GemvProduct>> {

    typedef typename Product<ParallelDenseMatrix, Rhs>::Scalar Scalar;

    template<typename Dest>
    static void scaleAndAddTo(Dest& dst, const ParallelDenseMatrix& lhs,
                              const Rhs& rhs, const Scalar& alpha) {
      const auto& mat = lhs.matrix();
      const Eigen::Index nrows = mat.rows();
      const Eigen::Index ncols = mat.cols();

      // Block-parallel GEMV: each thread gets a contiguous block of rows
      // and uses Eigen's vectorized matrix-vector multiply internally.
      // This preserves Eigen's optimized accumulation (better numerical
      // precision and throughput than per-row dot products).
      #pragma omp parallel
      {
        int nthreads = omp_get_num_threads();
        int tid = omp_get_thread_num();
        Eigen::Index chunk = (nrows + nthreads - 1) / nthreads;
        Eigen::Index start = tid * chunk;
        Eigen::Index end = std::min(start + chunk, nrows);
        if (start < end) {
          dst.segment(start, end - start).noalias() +=
              alpha * mat.block(start, 0, end - start, ncols) * rhs;
        }
      }
    }
  };

}
}

static void require_linear_system(const Ref<const ComplexMatrix> &A,
                                  const Ref<const ComplexVector> &b) {
  require(A.rows() == A.cols(), "bicgstab: A must be a square matrix");
  require(b.size() == A.rows(), "bicgstab: the size of b must match A");
}

static void require_block_preconditioner(const Ref<const ComplexMatrix> &M_inv_blocks,
                                         int block_size, int size) {
  require(block_size >= 1 && size % block_size == 0,
          "block_size must be positive and divide the size of the linear system");
  require(M_inv_blocks.rows() == size && M_inv_blocks.cols() == block_size,
          "M_inv_blocks must have shape [size, block_size]");
}

ComplexVector bicgstab(const Ref<const ComplexMatrix> &A,
                       const Ref<const ComplexVector> &b, int maxiter,
                       double tolerance) {

  require_linear_system(A, b);

  int size = b.size();

  ComplexVector x_prev = b;
  ComplexVector r_prev = b - A * x_prev;

  double error = (r_prev).norm();
  if (error < tolerance)
    return x_prev;

  ComplexVector r_hat = r_prev;

  complex<double> rho_prev = 1;
  complex<double> alpha = 1;
  complex<double> w_prev = 1;

  ComplexVector v_prev = ComplexVector::Zero(size);
  ComplexVector p_prev = ComplexVector::Zero(size);

  int current_iteration = 1;

  while (true) {
    complex<double> rho_i = r_hat.dot(r_prev);
    complex<double> beta = (rho_i / rho_prev) * (alpha / w_prev);
    ComplexVector pi = r_prev + beta * (p_prev - w_prev * v_prev);
    ComplexVector vi = A * pi;

    alpha = rho_i / r_hat.dot(vi);
    ComplexVector h = x_prev + alpha * pi;

    ComplexVector s = r_prev - alpha * vi;
    ComplexVector t = A * s;
    complex<double> w_i = t.dot(s) / t.dot(t);
    ComplexVector xi = h + w_i * s;
    ComplexVector ri = s - w_i * t;

    error = ri.norm();
    if (error < tolerance || current_iteration > maxiter)
      return xi;

    x_prev = xi;
    r_prev = ri;
    rho_prev = rho_i;
    v_prev = vi;
    p_prev = pi;
    w_prev = w_i;

    current_iteration += 1;
  }
}

bicgstab_result bicgstab_profiled(const Ref<const ComplexMatrix> &A,
                       const Ref<const ComplexVector> &b, int maxiter,
                       double tolerance) {

  require_linear_system(A, b);

  int size = b.size();

  // step 1
  ComplexVector x_prev = b;
  ComplexVector r_prev = b - A * x_prev;

  double error = (r_prev).norm();
  if (error < tolerance)
    return {x_prev, 0, error};

  // step 2
  ComplexVector r_hat = r_prev;

  // step 3
  complex<double> rho_prev = 1;
  complex<double> alpha = 1;
  complex<double> w_prev = 1;

  // step 4
  ComplexVector v_prev = ComplexVector::Zero(size);
  ComplexVector p_prev = ComplexVector::Zero(size);

  // step 5
  int current_iteration = 1;

  while (true) {
    complex<double> rho_i = r_hat.dot(r_prev);
    complex<double> beta = (rho_i / rho_prev) * (alpha / w_prev);
    ComplexVector pi = r_prev + beta * (p_prev - w_prev * v_prev);
    ComplexVector vi = A * pi;

    alpha = rho_i / r_hat.dot(vi);
    ComplexVector h = x_prev + alpha * pi;

    ComplexVector s = r_prev - alpha * vi;
    ComplexVector t = A * s;
    complex<double> w_i = t.dot(s) / t.dot(t);
    ComplexVector xi = h + w_i * s;
    ComplexVector ri = s - w_i * t;

    error = ri.norm();
    if (error < tolerance || current_iteration > maxiter)
      return {xi, current_iteration, error};

    x_prev = xi;
    r_prev = ri;
    rho_prev = rho_i;
    v_prev = vi;
    p_prev = pi;
    w_prev = w_i;

    current_iteration += 1;
  }
}

ComplexVector apply_block_preconditioner(
    const Ref<const ComplexMatrix> &M_inv_blocks,
    const Ref<const ComplexVector> &x, int block_size) {

  int size = x.size();
  int N = size / block_size;
  ComplexVector result(size);

#pragma omp parallel for
  for (int i = 0; i < N; i++) {
    int offset = i * block_size;
    result.segment(offset, block_size) =
        M_inv_blocks.block(offset, 0, block_size, block_size) *
        x.segment(offset, block_size);
  }

  return result;
}

bicgstab_result bicgstab_preconditioned_profiled(
    const Ref<const ComplexMatrix> &A, const Ref<const ComplexVector> &b,
    const Ref<const ComplexMatrix> &M_inv_blocks, int block_size, int maxiter,
    double tolerance) {

  require_linear_system(A, b);
  require_block_preconditioner(M_inv_blocks, block_size, b.size());

  int size = b.size();

  ComplexVector x_prev = b;
  ComplexVector r_prev = b - A * x_prev;

  double error = r_prev.norm();
  if (error < tolerance)
    return {x_prev, 0, error};

  ComplexVector r_hat = r_prev;

  complex<double> rho_prev = 1;
  complex<double> alpha = 1;
  complex<double> w_prev = 1;

  ComplexVector v_prev = ComplexVector::Zero(size);
  ComplexVector p_prev = ComplexVector::Zero(size);

  int current_iteration = 1;

  while (true) {
    complex<double> rho_i = r_hat.dot(r_prev);
    complex<double> beta = (rho_i / rho_prev) * (alpha / w_prev);
    ComplexVector pi = r_prev + beta * (p_prev - w_prev * v_prev);

    ComplexVector p_hat = apply_block_preconditioner(M_inv_blocks, pi, block_size);
    ComplexVector vi = A * p_hat;

    alpha = rho_i / r_hat.dot(vi);
    ComplexVector h = x_prev + alpha * p_hat;

    ComplexVector s = r_prev - alpha * vi;

    ComplexVector s_hat = apply_block_preconditioner(M_inv_blocks, s, block_size);
    ComplexVector t = A * s_hat;

    complex<double> w_i = t.dot(s) / t.dot(t);
    ComplexVector xi = h + w_i * s_hat;
    ComplexVector ri = s - w_i * t;

    error = ri.norm();
    if (error < tolerance || current_iteration > maxiter)
      return {xi, current_iteration, error};

    x_prev = xi;
    r_prev = ri;
    rho_prev = rho_i;
    v_prev = vi;
    p_prev = pi;
    w_prev = w_i;

    current_iteration += 1;
  }
}

// Custom Eigen preconditioner wrapping block-diagonal inverse
struct BlockDiagonalPreconditioner {
  const Ref<const ComplexMatrix>* M_inv_blocks_ptr;
  int block_size;
  int m_rows;

  BlockDiagonalPreconditioner() : M_inv_blocks_ptr(nullptr), block_size(0), m_rows(0) {}

  template <typename MatrixType>
  BlockDiagonalPreconditioner& analyzePattern(const MatrixType&) { return *this; }

  template <typename MatrixType>
  BlockDiagonalPreconditioner& factorize(const MatrixType&) { return *this; }

  template <typename MatrixType>
  BlockDiagonalPreconditioner& compute(const MatrixType& mat) {
    m_rows = mat.rows();
    return *this;
  }

  Eigen::ComputationInfo info() const { return Eigen::Success; }

  int rows() const { return m_rows; }
  int cols() const { return m_rows; }

  ComplexVector solve(const ComplexVector& x) const {
    return apply_block_preconditioner(*M_inv_blocks_ptr, x, block_size);
  }
};

static double relative_residual(const ParallelDenseMatrix &A,
                                const Ref<const ComplexVector> &x,
                                const Ref<const ComplexVector> &b) {
  ComplexVector Ax = ComplexVector::Zero(b.size());
  Ax += A * x;

  double b_norm = b.norm();
  double r_norm = (b - Ax).norm();
  return (b_norm == 0) ? r_norm : r_norm / b_norm;
}

// Solve (I + agg_tmatrix)*x = p_src
// The iterative solver can stagnate or diverge, and the residual that it tracks
// internally can drift from the true residual. Its solution is only accepted if
// the true residual is below the tolerance; otherwise, solve directly.
template <typename Preconditioner, typename Setup>
static linear_solve_result solve_impl(const Ref<const ComplexMatrix> &agg_tmatrix,
                                      const Ref<const ComplexVector> &p_src,
                                      solver method, Setup setup_preconditioner) {

  const double tolerance = 1e-5;
  const int max_restarts = 3;

  require(agg_tmatrix.rows() == agg_tmatrix.cols(),
          "solve_linear_system: agg_tmatrix must be a square matrix");
  require(p_src.size() == agg_tmatrix.rows(),
          "solve_linear_system: the size of p_src must match agg_tmatrix");

  ComplexMatrix interaction_matrix = agg_tmatrix;
  for (int i = 0; i < interaction_matrix.cols(); i++)
    interaction_matrix(i, i) += 1;

  ParallelDenseMatrix par_mat(interaction_matrix);

  if (method != solver::exact) {
    Eigen::BiCGSTAB<ParallelDenseMatrix, Preconditioner> iterative;
    setup_preconditioner(iterative.preconditioner());
    iterative.setTolerance(tolerance);
    iterative.setMaxIterations(1000);
    iterative.compute(par_mat);

    ComplexVector x = iterative.solve(p_src);
    double residual = relative_residual(par_mat, x, p_src);

    // converged according to the internal residual, but not to the true one
    for (int i = 0; i < max_restarts && residual > tolerance &&
                    iterative.info() == Eigen::Success; i++) {
      ComplexVector guess = x;
      x = iterative.solveWithGuess(p_src, guess);
      residual = relative_residual(par_mat, x, p_src);
    }

    if (residual <= tolerance)
      return {x, residual, false};
  }

  ComplexVector x = interaction_matrix.partialPivLu().solve(p_src);
  return {x, relative_residual(par_mat, x, p_src), method != solver::exact};
}

linear_solve_result solve_linear_system_preconditioned(
    const Ref<const ComplexMatrix> &agg_tmatrix,
    const Ref<const ComplexVector> &p_src,
    const Ref<const ComplexMatrix> &M_inv_blocks, int block_size,
    solver method) {

  require_block_preconditioner(M_inv_blocks, block_size, p_src.size());

  return solve_impl<BlockDiagonalPreconditioner>(
      agg_tmatrix, p_src, method, [&](BlockDiagonalPreconditioner &preconditioner) {
        preconditioner.M_inv_blocks_ptr = &M_inv_blocks;
        preconditioner.block_size = block_size;
      });
}

linear_solve_result solve_linear_system(const Ref<const ComplexMatrix> &agg_tmatrix,
                                        const Ref<const ComplexVector> &p_src,
                                        solver method) {

  return solve_impl<Eigen::IdentityPreconditioner>(
      agg_tmatrix, p_src, method, [](Eigen::IdentityPreconditioner &) {});
}

ComplexMatrix sphere_aggregate_tmatrix(const Ref<const position_t> &positions,
                                       const Ref<const ComplexMatrix> &mie,
                                       double k) {

  require(mie.rows() == positions.rows(),
          "sphere_aggregate_tmatrix: mie must have one row per particle");
  require(mie.cols() % 2 == 0, "sphere_aggregate_tmatrix: mie must have 2*lmax columns");

  int lmax = mie.cols() / 2;
  int rmax = lmax_to_rmax(lmax);
  int Nparticles = positions.rows();
  int size = 2 * rmax * Nparticles;

  ComplexMatrix agg_tmatrix = ComplexMatrix::Zero(size, size);

  if (Nparticles == 1)
    return agg_tmatrix;

  int N = Nparticles * (Nparticles - 1) / 2;
  Array ivals(N);
  Array jvals(N);
  int counter = 0;

  for (int i = 0; i < Nparticles; i++) {
    for (int j = i + 1; j < Nparticles; j++) {
      ivals(counter) = i;
      jvals(counter) = j;
      counter += 1;
    }
  }

  auto vsh_precompute = create_vsh_cache_map(lmax);

#pragma omp parallel for
  for (int ij = 0; ij < N; ij++) {
    int i = ivals(ij);
    int j = jvals(ij);

    Vector3d dji = positions.row(i) - positions.row(j);

    double rad = dji.norm();
    double theta = acos(dji(2) / rad);
    double phi = atan2(dji(1), dji(0));

    vsh_translation_insert_pair(agg_tmatrix, mie, i, j, rad, theta, phi, k,
                                vsh_precompute);
  }

  return agg_tmatrix;
}

ComplexMatrix particle_aggregate_tmatrix(const Ref<const position_t> &positions,
                                         const tmatrix_t &tmatrix, double k) {

  require(tmatrix.dimensions()[0] == positions.rows(),
          "particle_aggregate_tmatrix: tmatrix must have one row per particle");
  require_mode_size(tmatrix.dimensions()[1],
                    "particle_aggregate_tmatrix: each T-matrix must have size 2*lmax*(lmax + 2)");

  int rmax = tmatrix.dimensions()[1] / 2;
  int lmax = rmax_to_lmax(rmax);

  int Nparticles = positions.rows();
  int size = 2 * rmax * Nparticles;

  ComplexMatrix agg_tmatrix = ComplexMatrix::Zero(size, size);

  if (Nparticles == 1)
    return agg_tmatrix;

  int N = Nparticles * (Nparticles - 1) / 2;
  Array ivals(N);
  Array jvals(N);
  int counter = 0;

  for (int i = 0; i < Nparticles; i++) {
    for (int j = i + 1; j < Nparticles; j++) {
      ivals(counter) = i;
      jvals(counter) = j;
      counter += 1;
    }
  }

  auto vsh_precompute = create_vsh_cache_map(lmax);

#pragma omp parallel for
  for (int ij = 0; ij < N; ij++) {
    int i = ivals(ij);
    int j = jvals(ij);

    Vector3d dji = positions.row(i) - positions.row(j);

    double rad = dji.norm();
    double theta = acos(dji(2) / rad);
    double phi = atan2(dji(1), dji(0));

    vsh_translation_insert_pair(agg_tmatrix, tmatrix, i, j, rad, theta, phi, k,
                                vsh_precompute);
  }

  return agg_tmatrix;
}

ComplexMatrix reflection_matrix_nia(const Ref<const position_t> &positions,
                                    const Ref<const ComplexMatrix> &mie,
                                    double k, complex<double> reflection,
                                    double z) {

  require(mie.rows() == positions.rows(),
          "reflection_matrix_nia: mie must have one row per particle");
  require(mie.cols() % 2 == 0, "reflection_matrix_nia: mie must have 2*lmax columns");

  int lmax = mie.cols() / 2;
  int rmax = lmax_to_rmax(lmax);
  int Nparticles = positions.rows();
  int size = 2 * rmax * Nparticles;

  ComplexMatrix R_matrix = ComplexMatrix::Zero(size, size);

  for (int i = 0; i < Nparticles; i++) {
    Vector3d pi = positions.row(i);
    pi(2) -= 2 * (pi(2) - z);
    for (int j = 0; j < Nparticles; j++) {
      Vector3d pj = positions.row(j);
      Vector3d dji = pi - pj;

      double rad = dji.norm();
      double theta = acos(dji(2) / rad);
      double phi = atan2(dji(1), dji(0));

      for (int n = 1; n < lmax + 1; n++) {
        for (int m = -n; m < n + 1; m++) {
          for (int v = 1; v < lmax + 1; v++) {
            for (int u = -v; u < v + 1; u++) {
              auto transfer = vsh_translation(m, n, u, v, rad, theta, phi, k,
                                              vsh_mode::outgoing);
              for (int a = 0; a < 2; a++) {
                for (int b = 0; b < 2; b++) {
                  complex<double> factor = -reflection * pow(-1, m + n + a + 1);
                  complex<double> val = transfer[(a + b) % 2];
                  int idx =
                      i * (2 * rmax) + a * (rmax) + n * (n + 2) - n + m - 1;
                  int idy =
                      j * (2 * rmax) + b * (rmax) + v * (v + 2) - v + u - 1;
                  R_matrix(idx, idy) = factor * val * mie(j, b * lmax + v - 1);
                }
              }
            }
          }
        }
      }
    }
  }

  return R_matrix;
}
