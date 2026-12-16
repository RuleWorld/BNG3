#pragma once

#include <complex>
#include <cstddef>
#include <vector>

namespace bng::analysis {

struct DenseMatrix {
    std::size_t rows = 0;
    std::size_t cols = 0;
    std::vector<double> data;

    DenseMatrix() = default;
    DenseMatrix(std::size_t r, std::size_t c, double val = 0.0)
        : rows(r), cols(c), data(r * c, val) {}

    double& operator()(std::size_t r, std::size_t c) { return data[r * cols + c]; }
    double operator()(std::size_t r, std::size_t c) const { return data[r * cols + c]; }

    static DenseMatrix identity(std::size_t n);
    DenseMatrix transpose() const;
    DenseMatrix matmul(const DenseMatrix& other) const;
    std::vector<double> matvec(const std::vector<double>& x) const;
};

struct RrefResult {
    DenseMatrix reduced;
    std::vector<std::size_t> pivotCols;
    std::size_t rank = 0;
};

struct EigenSymmetricResult {
    std::vector<double> eigenvalues;   // sorted descending
    DenseMatrix eigenvectors;          // columns are eigenvectors
};

struct SvdResult {
    DenseMatrix U;                     // rows x rows
    std::vector<double> singularValues;// min(rows, cols) descending
    DenseMatrix V;                     // cols x cols (A = U * diag(S) * V^T)
    std::size_t rank = 0;
};

struct RealSchurResult {
    DenseMatrix U; // orthogonal: A = U * T * U^T
    DenseMatrix T; // quasi-upper-triangular
    std::vector<std::complex<double>> eigenvalues;
};

struct ConservedSubspaceResult {
    std::size_t fullDim = 0;
    std::size_t reducedDim = 0;
    std::vector<std::size_t> independentIndices; // indices in full state (size r)
    std::vector<std::size_t> dependentIndices;   // dynamic dependent indices
    std::vector<std::size_t> fixedIndices;       // fixed ($) indices
    DenseMatrix L;                               // fullDim x reducedDim (dX_full = L * dX_I)
    DenseMatrix conservationLaws;                // (#laws) x fullDim (left nullspace over dynamic species)
};

class DenseLinAlg {
public:
    static RrefResult rref(const DenseMatrix& A, double tol = 1e-10);
    static std::size_t matrixRank(const DenseMatrix& A, double tol = 1e-10);
    static DenseMatrix leftNullspace(const DenseMatrix& N, double tol = 1e-10);

    static ConservedSubspaceResult conservedSubspace(
        const DenseMatrix& stoichiometry,
        const std::vector<bool>& fixedSpecies,
        double tol = 1e-10);

    static std::vector<double> solveLU(const DenseMatrix& A, const std::vector<double>& b);
    static bool trySolveLU(const DenseMatrix& A, const std::vector<double>& b, std::vector<double>& x);
    static bool invertMatrix(const DenseMatrix& A, DenseMatrix& invOut);

    static void qrDecomposition(const DenseMatrix& A, DenseMatrix& Q, DenseMatrix& R);
    static SvdResult svd(const DenseMatrix& A, double tol = 1e-10);

    static EigenSymmetricResult jacobiEigen(const DenseMatrix& A, int maxSweeps = 100);
    static RealSchurResult francisQrSchur(const DenseMatrix& A, int maxIter = 300);
    static std::vector<std::complex<double>> francisQrEigen(const DenseMatrix& A);

    // Solve continuous Lyapunov equation: A * Sigma + Sigma * A^T + Q = 0
    // Uses Bartels-Stewart via real Schur decomposition of A.
    static DenseMatrix solveLyapunov(const DenseMatrix& A, const DenseMatrix& Q);

    // Chi-squared quantile for profile likelihood confidence intervals
    static double chi2Quantile(double p, int df = 1);
};

} // namespace bng::analysis
