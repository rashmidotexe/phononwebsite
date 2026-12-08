#include <complex>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

extern "C" int solve_hermitian_eigen(
    int size,
    const double* matrix_interleaved,
    double* eigenvalues_out,
    double* eigenvectors_out
) {
    using Complex = std::complex<double>;
    using MatrixXcd = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
    using VectorXd = Eigen::VectorXd;

    if (size <= 0 || !matrix_interleaved || !eigenvalues_out || !eigenvectors_out) {
        return 2;
    }

    Eigen::Map<const MatrixXcd> matrix(
        reinterpret_cast<const Complex*>(matrix_interleaved),
        size,
        size
    );
    MatrixXcd hermitian = matrix;

    Eigen::SelfAdjointEigenSolver<MatrixXcd> solver(hermitian, Eigen::ComputeEigenvectors);
    if (solver.info() != Eigen::Success) {
        return 1;
    }

    Eigen::Map<VectorXd>(eigenvalues_out, size) = solver.eigenvalues();
    Eigen::Map<MatrixXcd>(reinterpret_cast<Complex*>(eigenvectors_out), size, size) = solver.eigenvectors();
    return 0;
}

// the eigenvalues only (ascending), without the eigenvectors: several times
// faster for large matrices (no back-transformation, no vector updates)
extern "C" int solve_hermitian_eigenvalues(
    int size,
    const double* matrix_interleaved,
    double* eigenvalues_out
) {
    using Complex = std::complex<double>;
    using MatrixXcd = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
    using VectorXd = Eigen::VectorXd;

    if (size <= 0 || !matrix_interleaved || !eigenvalues_out) {
        return 2;
    }

    Eigen::Map<const MatrixXcd> matrix(
        reinterpret_cast<const Complex*>(matrix_interleaved),
        size,
        size
    );
    MatrixXcd hermitian = matrix;

    Eigen::SelfAdjointEigenSolver<MatrixXcd> solver(hermitian, Eigen::EigenvaluesOnly);
    if (solver.info() != Eigen::Success) {
        return 1;
    }

    Eigen::Map<VectorXd>(eigenvalues_out, size) = solver.eigenvalues();
    return 0;
}

// one matrix kept between calls (WebAssembly memory does not shrink anyway): the
// caller writes the lower triangle of a hermitian matrix into it (column-major,
// interleaved re, im) and solve_buffer_eigenvalues overwrites it while finding the
// eigenvalues. One copy of the matrix in memory instead of three; the steps are
// those of SelfAdjointEigenSolver::compute (Eigen 3.4/3.5), so the eigenvalues are
// the same to the last bit.
namespace {
using BufferComplex = std::complex<double>;
using BufferMatrix = Eigen::Matrix<BufferComplex, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
BufferMatrix buffer_matrix;
}

extern "C" double* matrix_buffer(int size) {
    if (size <= 0) {
        return nullptr;
    }
    if (buffer_matrix.rows() != size) {
        buffer_matrix.resize(size, size);
    }
    return reinterpret_cast<double*>(buffer_matrix.data());
}

extern "C" int solve_buffer_eigenvalues(int size, double* eigenvalues_out) {
    using RealVector = Eigen::VectorXd;
    using SolverType = Eigen::SelfAdjointEigenSolver<BufferMatrix>;
    using Tridiagonalization = Eigen::Tridiagonalization<BufferMatrix>;

    if (size <= 0 || buffer_matrix.rows() != size || !eigenvalues_out) {
        return 2;
    }
    BufferMatrix& mat = buffer_matrix;
    if (size == 1) {
        eigenvalues_out[0] = mat(0, 0).real();
        return 0;
    }
    // compute(): mat = matrix.triangularView<Lower>() (the upper part zero), scaled
    // to [-1, 1]
    mat.template triangularView<Eigen::StrictlyUpper>().setZero();
    double scale = mat.cwiseAbs().maxCoeff();
    if (scale == 0.0) {
        scale = 1.0;
    }
    mat.template triangularView<Eigen::Lower>() /= scale;
    RealVector diag(size);
    typename Tridiagonalization::SubDiagonalType subdiag(size - 1);
    typename Tridiagonalization::CoeffVectorType hcoeffs(size - 1);
    typename SolverType::VectorType workspace;
    Eigen::internal::tridiagonalization_inplace(mat, diag, subdiag, hcoeffs, workspace, false);
    Eigen::ComputationInfo info = Eigen::internal::computeFromTridiagonal_impl(diag, subdiag, 30, false, mat);
    if (info != Eigen::Success) {
        return 1;
    }
    diag *= scale;
    Eigen::Map<RealVector>(eigenvalues_out, size) = diag;
    return 0;
}

// acc += W W^H (first `positive` columns of W) - W W^H (the rest), lower triangle
// only: the reciprocal-space dipole-dipole sum of gonze.js, one column per G
// vector. W is size x count, acc size x size, both column-major interleaved
// complex; the two buffers are kept between calls.
namespace {
BufferMatrix rank_columns;
BufferMatrix rank_sum;
}

extern "C" double* rank_columns_buffer(int size, int count) {
    if (size <= 0 || count <= 0) {
        return nullptr;
    }
    if (rank_columns.rows() != size || rank_columns.cols() != count) {
        rank_columns.resize(size, count);
    }
    return reinterpret_cast<double*>(rank_columns.data());
}

extern "C" double* rank_sum_buffer(int size) {
    if (size <= 0) {
        return nullptr;
    }
    if (rank_sum.rows() != size) {
        rank_sum.resize(size, size);
    }
    return reinterpret_cast<double*>(rank_sum.data());
}

extern "C" int hermitian_rank_update(int size, int count, int positive) {
    if (size <= 0 || rank_sum.rows() != size || rank_columns.rows() != size || count > rank_columns.cols() ||
        positive < 0 || positive > count) {
        return 2;
    }
    rank_sum.setZero();
    if (positive > 0) {
        rank_sum.selfadjointView<Eigen::Lower>().rankUpdate(rank_columns.leftCols(positive), 1.0);
    }
    if (count > positive) {
        rank_sum.selfadjointView<Eigen::Lower>().rankUpdate(rank_columns.middleCols(positive, count - positive), -1.0);
    }
    return 0;
}
