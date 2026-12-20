#include "analysis/DenseLinAlg.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace bng::analysis {

DenseMatrix DenseMatrix::identity(std::size_t n) {
    DenseMatrix m(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        m(i, i) = 1.0;
    }
    return m;
}

DenseMatrix DenseMatrix::transpose() const {
    DenseMatrix t(cols, rows, 0.0);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            t(j, i) = (*this)(i, j);
        }
    }
    return t;
}

DenseMatrix DenseMatrix::matmul(const DenseMatrix& other) const {
    if (cols != other.rows) {
        throw std::invalid_argument("DenseMatrix::matmul dimension mismatch");
    }
    DenseMatrix out(rows, other.cols, 0.0);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t k = 0; k < cols; ++k) {
            const double aik = (*this)(i, k);
            if (aik == 0.0) continue;
            for (std::size_t j = 0; j < other.cols; ++j) {
                out(i, j) += aik * other(k, j);
            }
        }
    }
    return out;
}

std::vector<double> DenseMatrix::matvec(const std::vector<double>& x) const {
    if (cols != x.size()) {
        throw std::invalid_argument("DenseMatrix::matvec dimension mismatch");
    }
    std::vector<double> out(rows, 0.0);
    for (std::size_t i = 0; i < rows; ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < cols; ++j) {
            s += (*this)(i, j) * x[j];
        }
        out[i] = s;
    }
    return out;
}

RrefResult DenseLinAlg::rref(const DenseMatrix& A, double tol) {
    RrefResult res;
    res.reduced = A;
    if (A.rows == 0 || A.cols == 0) {
        return res;
    }

    auto& M = res.reduced;
    std::size_t pivotRow = 0;
    for (std::size_t col = 0; col < M.cols && pivotRow < M.rows; ++col) {
        double maxVal = 0.0;
        std::size_t maxRow = pivotRow;
        for (std::size_t r = pivotRow; r < M.rows; ++r) {
            const double v = std::abs(M(r, col));
            if (v > maxVal) {
                maxVal = v;
                maxRow = r;
            }
        }
        if (maxVal <= tol) {
            continue;
        }
        if (maxRow != pivotRow) {
            for (std::size_t c = 0; c < M.cols; ++c) {
                std::swap(M(pivotRow, c), M(maxRow, c));
            }
        }
        const double piv = M(pivotRow, col);
        for (std::size_t c = col; c < M.cols; ++c) {
            M(pivotRow, c) /= piv;
        }
        M(pivotRow, col) = 1.0;

        for (std::size_t r = 0; r < M.rows; ++r) {
            if (r == pivotRow) continue;
            const double factor = M(r, col);
            if (std::abs(factor) <= tol) {
                M(r, col) = 0.0;
                continue;
            }
            for (std::size_t c = col; c < M.cols; ++c) {
                M(r, c) -= factor * M(pivotRow, c);
            }
            M(r, col) = 0.0;
        }
        res.pivotCols.push_back(col);
        ++pivotRow;
    }
    res.rank = pivotRow;
    for (double& v : M.data) {
        if (std::abs(v) <= tol) v = 0.0;
    }
    return res;
}

std::size_t DenseLinAlg::matrixRank(const DenseMatrix& A, double tol) {
    return rref(A, tol).rank;
}

DenseMatrix DenseLinAlg::leftNullspace(const DenseMatrix& N, double tol) {
    const std::size_t nRows = N.rows;
    const std::size_t nCols = N.cols;
    if (nRows == 0) {
        return DenseMatrix(0, 0);
    }
    if (nCols == 0) {
        return DenseMatrix::identity(nRows);
    }

    // Row-reduce [N | I]
    DenseMatrix aug(nRows, nCols + nRows, 0.0);
    for (std::size_t i = 0; i < nRows; ++i) {
        for (std::size_t j = 0; j < nCols; ++j) {
            aug(i, j) = N(i, j);
        }
        aug(i, nCols + i) = 1.0;
    }

    std::size_t pivotRow = 0;
    for (std::size_t col = 0; col < nCols && pivotRow < nRows; ++col) {
        double maxVal = std::abs(aug(pivotRow, col));
        std::size_t maxRow = pivotRow;
        for (std::size_t r = pivotRow + 1; r < nRows; ++r) {
            const double v = std::abs(aug(r, col));
            if (v > maxVal) {
                maxVal = v;
                maxRow = r;
            }
        }
        if (maxVal <= tol) continue;

        if (maxRow != pivotRow) {
            for (std::size_t c = 0; c < aug.cols; ++c) {
                std::swap(aug(pivotRow, c), aug(maxRow, c));
            }
        }
        const double scale = aug(pivotRow, col);
        for (std::size_t c = 0; c < aug.cols; ++c) {
            aug(pivotRow, c) /= scale;
        }
        for (std::size_t r = 0; r < nRows; ++r) {
            if (r == pivotRow) continue;
            const double factor = aug(r, col);
            if (std::abs(factor) <= tol) continue;
            for (std::size_t c = 0; c < aug.cols; ++c) {
                aug(r, c) -= factor * aug(pivotRow, c);
            }
        }
        ++pivotRow;
    }

    std::vector<std::vector<double>> basis;
    for (std::size_t r = 0; r < nRows; ++r) {
        bool zeroLeft = true;
        for (std::size_t c = 0; c < nCols; ++c) {
            if (std::abs(aug(r, c)) > tol) {
                zeroLeft = false;
                break;
            }
        }
        if (!zeroLeft) continue;

        std::vector<double> vec(nRows, 0.0);
        for (std::size_t i = 0; i < nRows; ++i) {
            vec[i] = aug(r, nCols + i);
        }
        for (std::size_t i = 0; i < nRows; ++i) {
            if (std::abs(vec[i]) > tol) {
                if (vec[i] < 0.0) {
                    for (double& x : vec) x = -x;
                }
                break;
            }
        }
        for (double& x : vec) {
            if (std::abs(x) <= tol) {
                x = 0.0;
            } else {
                const double rounded = std::round(x);
                if (std::abs(x - rounded) <= tol) x = rounded;
            }
        }
        basis.push_back(std::move(vec));
    }

    DenseMatrix out(basis.size(), nRows, 0.0);
    for (std::size_t i = 0; i < basis.size(); ++i) {
        for (std::size_t j = 0; j < nRows; ++j) {
            out(i, j) = basis[i][j];
        }
    }
    return out;
}

ConservedSubspaceResult DenseLinAlg::conservedSubspace(
    const DenseMatrix& stoichiometry,
    const std::vector<bool>& fixedSpecies,
    double tol) {
    ConservedSubspaceResult res;
    const std::size_t nSpecies = stoichiometry.rows;
    const std::size_t nRxns = stoichiometry.cols;
    res.fullDim = nSpecies;

    std::vector<std::size_t> dynIndices;
    for (std::size_t i = 0; i < nSpecies; ++i) {
        const bool isFixed = (i < fixedSpecies.size()) ? fixedSpecies[i] : false;
        if (isFixed) {
            res.fixedIndices.push_back(i);
        } else {
            dynIndices.push_back(i);
        }
    }

    const std::size_t nDyn = dynIndices.size();
    if (nDyn == 0 || nRxns == 0) {
        res.reducedDim = 0;
        res.L = DenseMatrix(nSpecies, 0, 0.0);
        res.conservationLaws = DenseMatrix(nDyn, nSpecies, 0.0);
        for (std::size_t k = 0; k < nDyn; ++k) {
            res.dependentIndices.push_back(dynIndices[k]);
            res.conservationLaws(k, dynIndices[k]) = 1.0;
        }
        return res;
    }

    // Build N_dyn (nDyn x nRxns) and find pivot columns of N_dyn^T (nRxns x nDyn).
    // The pivot columns of N_dyn^T give a maximal linearly independent subset
    // of dynamic species (the independent coordinates I), and the RREF of N_dyn^T
    // immediately gives the dependence matrix M such that N_D = M * N_I!
    DenseMatrix N_dynT(nRxns, nDyn, 0.0);
    for (std::size_t i = 0; i < nDyn; ++i) {
        for (std::size_t r = 0; r < nRxns; ++r) {
            N_dynT(r, i) = stoichiometry(dynIndices[i], r);
        }
    }

    const RrefResult rr = rref(N_dynT, tol);
    const std::size_t rank = rr.rank;
    res.reducedDim = rank;

    std::vector<bool> isPivotCol(nDyn, false);
    for (std::size_t p = 0; p < rr.pivotCols.size(); ++p) {
        const std::size_t col = rr.pivotCols[p];
        isPivotCol[col] = true;
        res.independentIndices.push_back(dynIndices[col]);
    }
    for (std::size_t i = 0; i < nDyn; ++i) {
        if (!isPivotCol[i]) {
            res.dependentIndices.push_back(dynIndices[i]);
        }
    }

    // Build L (nSpecies x rank):
    // Row dynIndices[pivotCols[k]] has 1 at column k.
    // Row dynIndices[depCol] has rr.reduced(p, depCol) at column p (because in RREF of N_dyn^T,
    // col(depCol) = sum_{p=0}^{rank-1} R(p, depCol) * col(pivotCols[p])).
    // Fixed species rows are all zeros.
    res.L = DenseMatrix(nSpecies, rank, 0.0);
    for (std::size_t p = 0; p < rank; ++p) {
        const std::size_t spIndep = dynIndices[rr.pivotCols[p]];
        res.L(spIndep, p) = 1.0;
    }
    for (std::size_t col = 0; col < nDyn; ++col) {
        if (isPivotCol[col]) continue;
        const std::size_t spDep = dynIndices[col];
        for (std::size_t p = 0; p < rank; ++p) {
            const double val = rr.reduced(p, col);
            res.L(spDep, p) = (std::abs(val) <= tol) ? 0.0 : val;
        }
    }

    // Build conservation laws over dynamic species: for each dependent species j,
    // X_j - sum_p L(j, p) * X_{indep_p} = const.
    const std::size_t nLaws = res.dependentIndices.size();
    res.conservationLaws = DenseMatrix(nLaws, nSpecies, 0.0);
    for (std::size_t l = 0; l < nLaws; ++l) {
        const std::size_t spDep = res.dependentIndices[l];
        res.conservationLaws(l, spDep) = 1.0;
        for (std::size_t p = 0; p < rank; ++p) {
            const double coeff = -res.L(spDep, p);
            if (std::abs(coeff) > tol) {
                res.conservationLaws(l, res.independentIndices[p]) = coeff;
            }
        }
    }

    return res;
}

namespace {

double maxMagnitude(const DenseMatrix& a) {
    double scale = 0.0;
    for (double v : a.data) {
        if (!std::isfinite(v)) throw std::invalid_argument("Expected finite matrix entries");
        scale = std::max(scale, std::abs(v));
    }
    return scale;
}

// Equilibrate each equation together with its right-hand side. Testing a
// pivot against a global matrix norm would conflate unrelated row units.
bool scaleEquations(DenseMatrix& matrix, std::vector<double>* rhs = nullptr) {
    for (std::size_t i = 0; i < matrix.rows; ++i) {
        double scale = 0.0;
        for (std::size_t j = 0; j < matrix.rows; ++j) {
            if (!std::isfinite(matrix(i, j))) return false;
            scale = std::max(scale, std::abs(matrix(i, j)));
        }
        if (scale == 0.0) return false;
        for (std::size_t j = 0; j < matrix.cols; ++j) matrix(i, j) /= scale;
        if (rhs) (*rhs)[i] /= scale;
    }
    return true;
}

} // namespace

bool DenseLinAlg::trySolveLU(const DenseMatrix& A, const std::vector<double>& b, std::vector<double>& x) {
    if (A.rows != A.cols || A.rows != b.size()) {
        return false;
    }
    const std::size_t n = A.rows;
    if (n == 0) {
        x.clear();
        return true;
    }

    constexpr double pivotTol = std::numeric_limits<double>::epsilon();
    DenseMatrix M = A;
    std::vector<double> rhs = b;
    if (!scaleEquations(M, &rhs)) return false;

    for (std::size_t k = 0; k < n; ++k) {
        double maxVal = std::abs(M(k, k));
        std::size_t maxRow = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            const double v = std::abs(M(i, k));
            if (v > maxVal) {
                maxVal = v;
                maxRow = i;
            }
        }
        if (maxVal <= pivotTol) {
            return false;
        }
        if (maxRow != k) {
            for (std::size_t j = k; j < n; ++j) {
                std::swap(M(k, j), M(maxRow, j));
            }
            std::swap(rhs[k], rhs[maxRow]);
        }
        const double piv = M(k, k);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = M(i, k) / piv;
            if (factor == 0.0) continue;
            for (std::size_t j = k + 1; j < n; ++j) {
                M(i, j) -= factor * M(k, j);
            }
            rhs[i] -= factor * rhs[k];
        }
    }

    x.assign(n, 0.0);
    for (std::size_t idx = n; idx-- > 0;) {
        double sum = rhs[idx];
        for (std::size_t j = idx + 1; j < n; ++j) {
            sum -= M(idx, j) * x[j];
        }
        if (std::abs(M(idx, idx)) <= pivotTol) {
            return false;
        }
        x[idx] = sum / M(idx, idx);
    }
    return true;
}

std::vector<double> DenseLinAlg::solveLU(const DenseMatrix& A, const std::vector<double>& b) {
    std::vector<double> x;
    if (!trySolveLU(A, b, x)) {
        throw std::runtime_error("DenseLinAlg::solveLU singular or invalid matrix");
    }
    return x;
}

bool DenseLinAlg::invertMatrix(const DenseMatrix& A, DenseMatrix& invOut) {
    if (A.rows != A.cols) return false;
    const std::size_t n = A.rows;
    invOut = DenseMatrix(n, n, 0.0);
    if (n == 0) return true;

    constexpr double pivotTol = std::numeric_limits<double>::epsilon();
    DenseMatrix aug(n, 2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) aug(i, j) = A(i, j);
        aug(i, n + i) = 1.0;
    }
    if (!scaleEquations(aug)) return false;

    for (std::size_t k = 0; k < n; ++k) {
        double maxVal = std::abs(aug(k, k));
        std::size_t maxRow = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            const double v = std::abs(aug(i, k));
            if (v > maxVal) {
                maxVal = v;
                maxRow = i;
            }
        }
        if (maxVal <= pivotTol) return false;
        if (maxRow != k) {
            for (std::size_t j = 0; j < 2 * n; ++j) {
                std::swap(aug(k, j), aug(maxRow, j));
            }
        }
        const double piv = aug(k, k);
        for (std::size_t j = 0; j < 2 * n; ++j) {
            aug(k, j) /= piv;
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (i == k) continue;
            const double factor = aug(i, k);
            if (factor == 0.0) continue;
            for (std::size_t j = 0; j < 2 * n; ++j) {
                aug(i, j) -= factor * aug(k, j);
            }
        }
    }

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            invOut(i, j) = aug(i, n + j);
        }
    }
    return true;
}

void DenseLinAlg::qrDecomposition(const DenseMatrix& A, DenseMatrix& Q, DenseMatrix& R) {
    const std::size_t m = A.rows;
    const std::size_t n = A.cols;
    Q = DenseMatrix::identity(m);
    R = A;
    const std::size_t limit = std::min(m, n);
    for (std::size_t k = 0; k < limit; ++k) {
        double normX = 0.0;
        for (std::size_t i = k; i < m; ++i) {
            normX = std::hypot(normX, R(i, k));
        }
        if (normX == 0.0) continue;

        const double alpha = (R(k, k) >= 0.0) ? -normX : normX;
        std::vector<double> v(m - k, 0.0);
        v[0] = R(k, k) / normX - alpha / normX;
        for (std::size_t i = k + 1; i < m; ++i) {
            v[i - k] = R(i, k) / normX;
        }
        double vNorm2 = 0.0;
        for (double val : v) vNorm2 += val * val;

        for (std::size_t j = k; j < n; ++j) {
            double dot = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                dot += v[i - k] * R(i, j);
            }
            const double coeff = 2.0 * dot / vNorm2;
            for (std::size_t i = k; i < m; ++i) {
                R(i, j) -= coeff * v[i - k];
            }
        }
        for (std::size_t i = k + 1; i < m; ++i) {
            R(i, k) = 0.0;
        }

        for (std::size_t i = 0; i < m; ++i) {
            double dot = 0.0;
            for (std::size_t j = k; j < m; ++j) {
                dot += Q(i, j) * v[j - k];
            }
            const double coeff = 2.0 * dot / vNorm2;
            for (std::size_t j = k; j < m; ++j) {
                Q(i, j) -= coeff * v[j - k];
            }
        }
    }
}

SvdResult DenseLinAlg::svd(const DenseMatrix& A, double tol) {
    // One-sided Jacobi SVD on A (m x n) via A^T A or direct column orthogonalization
    // If m < n, compute SVD of A^T and swap U/V.
    const bool transposed = (A.rows < A.cols);
    DenseMatrix W = transposed ? A.transpose() : A;
    // Keep column dot products in range regardless of the input units.
    const double scale = maxMagnitude(W);
    if (scale > 0.0) {
        for (double& v : W.data) v /= scale;
    }
    const std::size_t m = W.rows;
    const std::size_t n = W.cols;

    DenseMatrix V = DenseMatrix::identity(n);
    constexpr int kMaxSweeps = 60;
    for (int sweep = 0; sweep < kMaxSweeps; ++sweep) {
        bool converged = true;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                double app = 0.0, aqq = 0.0, apq = 0.0;
                for (std::size_t i = 0; i < m; ++i) {
                    const double wp = W(i, p);
                    const double wq = W(i, q);
                    app += wp * wp;
                    aqq += wq * wq;
                    apq += wp * wq;
                }
                if (std::abs(apq) <= 1e-14 * std::sqrt(app) * std::sqrt(aqq)) {
                    continue;
                }
                converged = false;
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::hypot(1.0, tau)))
                    : (-1.0 / (-tau + std::hypot(1.0, tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;

                for (std::size_t i = 0; i < m; ++i) {
                    const double wp = W(i, p);
                    const double wq = W(i, q);
                    W(i, p) = c * wp - s * wq;
                    W(i, q) = s * wp + c * wq;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    const double vp = V(i, p);
                    const double vq = V(i, q);
                    V(i, p) = c * vp - s * vq;
                    V(i, q) = s * vp + c * vq;
                }
            }
        }
        if (converged) break;
    }

    std::vector<double> sigma(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        double norm2 = 0.0;
        for (std::size_t i = 0; i < m; ++i) norm2 += W(i, j) * W(i, j);
        sigma[j] = std::sqrt(norm2);
    }

    // Sort singular values descending
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return sigma[a] > sigma[b];
    });

    DenseMatrix U(m, m, 0.0);
    DenseMatrix Vsorted(n, n, 0.0);
    std::vector<double> Ssorted(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t src = order[j];
        Ssorted[j] = sigma[src] * scale;
        for (std::size_t i = 0; i < n; ++i) Vsorted(i, j) = V(i, src);
        if (sigma[src] > 0.0) {
            for (std::size_t i = 0; i < m; ++i) {
                U(i, j) = W(i, src) / sigma[src];
            }
        }
    }
    // Complete orthonormal basis for remaining columns of U via modified Gram-Schmidt
    for (std::size_t j = 0; j < m; ++j) {
        double norm2 = 0.0;
        for (std::size_t i = 0; i < m; ++i) norm2 += U(i, j) * U(i, j);
        if (norm2 > 0.5) continue;
        // Try standard basis vectors e_k
        for (std::size_t k = 0; k < m; ++k) {
            std::vector<double> cand(m, 0.0);
            cand[k] = 1.0;
            for (std::size_t prev = 0; prev < m; ++prev) {
                double pnorm2 = 0.0;
                for (std::size_t i = 0; i < m; ++i) pnorm2 += U(i, prev) * U(i, prev);
                if (pnorm2 < 0.5) continue;
                double dot = 0.0;
                for (std::size_t i = 0; i < m; ++i) dot += cand[i] * U(i, prev);
                for (std::size_t i = 0; i < m; ++i) cand[i] -= dot * U(i, prev);
            }
            double cnorm2 = 0.0;
            for (double v : cand) cnorm2 += v * v;
            if (cnorm2 > 1e-12) {
                const double inv = 1.0 / std::sqrt(cnorm2);
                for (std::size_t i = 0; i < m; ++i) U(i, j) = cand[i] * inv;
                break;
            }
        }
    }

    SvdResult res;
    if (!transposed) {
        res.U = std::move(U);
        res.V = std::move(Vsorted);
    } else {
        res.U = std::move(Vsorted);
        res.V = std::move(U);
    }
    res.singularValues = std::move(Ssorted);
    const double sMax = res.singularValues.empty() ? 0.0 : res.singularValues.front();
    const double cutoff = tol * sMax;
    res.rank = 0;
    for (double s : res.singularValues) {
        if (s > cutoff) ++res.rank;
    }
    return res;
}

EigenSymmetricResult DenseLinAlg::jacobiEigen(const DenseMatrix& A, int maxSweeps) {
    if (A.rows != A.cols) {
        throw std::invalid_argument("jacobiEigen requires a square matrix");
    }
    const std::size_t n = A.rows;
    EigenSymmetricResult res;
    res.eigenvectors = DenseMatrix::identity(n);
    if (n == 0) return res;

    DenseMatrix M(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            M(i, j) = 0.5 * (A(i, j) + A(j, i));
        }
    }
    DenseMatrix V = DenseMatrix::identity(n);

    const double tolerance = std::numeric_limits<double>::epsilon() * maxMagnitude(M);
    for (int sweep = 0; ; ++sweep) {
        double offMax = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                offMax = std::max(offMax, std::abs(M(p, q)));
            }
        }
        if (offMax <= tolerance) break;
        if (sweep >= maxSweeps) throw std::runtime_error("Jacobi eigensolver did not converge");

        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = M(p, q);
                if (std::abs(apq) <= tolerance) continue;

                const double app = M(p, p);
                const double aqq = M(q, q);
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::hypot(1.0, tau)))
                    : (-1.0 / (-tau + std::hypot(1.0, tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;

                M(p, p) = app - t * apq;
                M(q, q) = aqq + t * apq;
                M(p, q) = 0.0;
                M(q, p) = 0.0;

                for (std::size_t r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = M(r, p);
                    const double arq = M(r, q);
                    M(r, p) = c * arp - s * arq;
                    M(p, r) = M(r, p);
                    M(r, q) = s * arp + c * arq;
                    M(q, r) = M(r, q);
                }

                for (std::size_t r = 0; r < n; ++r) {
                    const double vrp = V(r, p);
                    const double vrq = V(r, q);
                    V(r, p) = c * vrp - s * vrq;
                    V(r, q) = s * vrp + c * vrq;
                }
            }
        }
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return M(a, a) > M(b, b);
    });

    res.eigenvalues.resize(n);
    res.eigenvectors = DenseMatrix(n, n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t src = order[j];
        res.eigenvalues[j] = M(src, src);
        for (std::size_t i = 0; i < n; ++i) {
            res.eigenvectors(i, j) = V(i, src);
        }
    }
    return res;
}

namespace {

// Balance matrix? Not strictly necessary for moderate N, but Householder Hessenberg +
// Francis double-shift QR (Golub & Van Loan / JAMA EigenvalueDecomposition port)
// is standard and rock-solid.
void hessenbergReduction(DenseMatrix& H, DenseMatrix& U) {
    const std::size_t n = H.rows;
    U = DenseMatrix::identity(n);
    if (n <= 2) return;

    std::vector<double> ort(n, 0.0);
    for (std::size_t m = 1; m + 1 < n; ++m) {
        double scale = 0.0;
        for (std::size_t i = m; i < n; ++i) {
            scale += std::abs(H(i, m - 1));
        }
        if (scale == 0.0) continue;

        double h = 0.0;
        for (std::size_t i = n; i-- > m;) {
            ort[i] = H(i, m - 1) / scale;
            h += ort[i] * ort[i];
        }
        double g = std::sqrt(h);
        if (ort[m] > 0.0) g = -g;
        h -= ort[m] * g;
        ort[m] -= g;

        for (std::size_t j = m; j < n; ++j) {
            double f = 0.0;
            for (std::size_t i = n; i-- > m;) f += ort[i] * H(i, j);
            f /= h;
            for (std::size_t i = m; i < n; ++i) H(i, j) -= f * ort[i];
        }
        for (std::size_t i = 0; i < n; ++i) {
            double f = 0.0;
            for (std::size_t j = n; j-- > m;) f += ort[j] * H(i, j);
            f /= h;
            for (std::size_t j = m; j < n; ++j) H(i, j) -= f * ort[j];
        }
        // Accumulate U <- U (I - ort ort^T / h) before clearing the
        // subdiagonal. The discarded entries cannot recover the reflector.
        for (std::size_t i = 0; i < n; ++i) {
            double f = 0.0;
            for (std::size_t j = m; j < n; ++j) f += U(i, j) * ort[j];
            f /= h;
            for (std::size_t j = m; j < n; ++j) U(i, j) -= f * ort[j];
        }
        H(m, m - 1) = scale * g;
        for (std::size_t i = m + 1; i < n; ++i) H(i, m - 1) = 0.0;
    }
}

void cdiv(double xr, double xi, double yr, double yi, double& zr, double& zi) {
    double r, d;
    if (std::abs(yr) > std::abs(yi)) {
        r = yi / yr;
        d = yr + r * yi;
        zr = (xr + r * xi) / d;
        zi = (xi - r * xr) / d;
    } else {
        r = yr / yi;
        d = yi + r * yr;
        zr = (r * xr + xi) / d;
        zi = (r * xi - xr) / d;
    }
}

} // namespace

RealSchurResult DenseLinAlg::francisQrSchur(const DenseMatrix& A, int maxIter) {
    if (A.rows != A.cols) {
        throw std::invalid_argument("francisQrSchur requires a square matrix");
    }
    RealSchurResult res;
    const std::size_t nn = A.rows;
    if (nn == 0) return res;
    if (nn == 1) {
        res.U = DenseMatrix::identity(1);
        res.T = A;
        res.eigenvalues = {{A(0, 0), 0.0}};
        return res;
    }

    DenseMatrix H = A;
    DenseMatrix V;
    hessenbergReduction(H, V);

    int n = static_cast<int>(nn) - 1;
    const double eps = std::numeric_limits<double>::epsilon();
    double norm = 0.0;
    for (std::size_t i = 0; i < nn; ++i) {
        for (std::size_t j = (i > 0 ? i - 1 : 0); j < nn; ++j) {
            norm += std::abs(H(i, j));
        }
    }

    double exshift = 0.0;
    double p = 0, q = 0, r = 0, s = 0, z = 0;
    int iter = 0;

    while (n >= 0) {
        // Look for single small sub-diagonal element
        int l = n;
        while (l > 0) {
            double tst = std::abs(H(l - 1, l - 1)) + std::abs(H(l, l));
            if (tst == 0.0) tst = norm;
            if (std::abs(H(l, l - 1)) <= eps * tst) {
                H(l, l - 1) = 0.0;
                break;
            }
            --l;
        }

        if (l == n) {
            // One root found
            H(n, n) += exshift;
            --n;
            iter = 0;
        } else if (l == n - 1) {
            // Two roots found (2x2 block): keep as real Schur 2x2 or standardize
            double w = H(n, n - 1) * H(n - 1, n);
            double pp = (H(n - 1, n - 1) - H(n, n)) / 2.0;
            double pp2 = pp * pp + w;
            double zz = std::sqrt(std::abs(pp2));
            H(n, n) += exshift;
            H(n - 1, n - 1) += exshift;
            double x = H(n, n);

            if (pp2 >= 0.0) {
                // Real pair: reduce 2x2 block to upper triangular
                zz = pp + ((pp >= 0.0) ? zz : -zz);
                double dx = x + zz;
                double dy = (zz != 0.0) ? (x - w / zz) : dx;
                (void)dx; (void)dy;
                double xx = H(n, n - 1);
                double ss = std::abs(xx) + std::abs(zz);
                if (ss > 0.0) {
                    double cp = xx / ss;
                    double qp = zz / ss;
                    double rr = std::sqrt(cp * cp + qp * qp);
                    if (rr > 0.0) {
                        cp /= rr;
                        qp /= rr;
                        for (int j = n - 1; j < static_cast<int>(nn); ++j) {
                            double tt = H(n - 1, j);
                            H(n - 1, j) = qp * tt + cp * H(n, j);
                            H(n, j) = qp * H(n, j) - cp * tt;
                        }
                        for (int i = 0; i <= n; ++i) {
                            double tt = H(i, n - 1);
                            H(i, n - 1) = qp * tt + cp * H(i, n);
                            H(i, n) = qp * H(i, n) - cp * tt;
                        }
                        for (std::size_t i = 0; i < nn; ++i) {
                            double tt = V(i, n - 1);
                            V(i, n - 1) = qp * tt + cp * V(i, n);
                            V(i, n) = qp * V(i, n) - cp * tt;
                        }
                    }
                }
                H(n, n - 1) = 0.0;
            }
            n -= 2;
            iter = 0;
        } else {
            // Form shift
            double x = H(n, n);
            double y = 0.0;
            double w = 0.0;
            if (l < n) {
                y = H(n - 1, n - 1);
                w = H(n, n - 1) * H(n - 1, n);
            }
            if (iter == 10) {
                exshift += x;
                for (int i = 0; i <= n; ++i) H(i, i) -= x;
                s = std::abs(H(n, n - 1)) + std::abs(H(n - 1, n - 2));
                x = y = 0.75 * s;
                w = -0.4375 * s * s;
            }
            if (iter == 30) {
                s = (y - x) / 2.0;
                s = s * s + w;
                if (s > 0.0) {
                    s = std::sqrt(s);
                    if (y < x) s = -s;
                    s = x - w / ((y - x) / 2.0 + s);
                    for (int i = 0; i <= n; ++i) H(i, i) -= s;
                    exshift += s;
                    x = y = w = 0.964;
                }
            }
            ++iter;
            if (iter > maxIter) throw std::runtime_error("Francis QR did not converge");

            // Look for two consecutive small sub-diagonal elements
            int m = n - 2;
            while (m >= l) {
                if (std::abs(H(m + 1, m)) == 0.0) {
                    p = 1.0;
                    q = 0.0;
                    r = 0.0;
                    break;
                }
                z = H(m, m);
                r = x - z;
                s = y - z;
                p = (r * s - w) / H(m + 1, m) + H(m, m + 1);
                q = H(m + 1, m + 1) - z - r - s;
                r = H(m + 2, m + 1);
                s = std::abs(p) + std::abs(q) + std::abs(r);
                if (s == 0.0) {
                    p = 1.0;
                    q = 0.0;
                    r = 0.0;
                    break;
                }
                p /= s; q /= s; r /= s;
                if (m == l) break;
                if (std::abs(H(m, m - 1)) * (std::abs(q) + std::abs(r)) <
                    eps * (std::abs(p) * (std::abs(H(m - 1, m - 1)) + std::abs(z) + std::abs(H(m + 1, m + 1))))) {
                    break;
                }
                --m;
            }

            for (int i = m + 2; i <= n; ++i) {
                H(i, i - 2) = 0.0;
                if (i > m + 2) H(i, i - 3) = 0.0;
            }

            // Double QR step involving rows l:n and columns m:n
            for (int k = m; k <= n - 1; ++k) {
                const bool notlast = (k != n - 1);
                if (k != m) {
                    p = H(k, k - 1);
                    q = H(k + 1, k - 1);
                    r = notlast ? H(k + 2, k - 1) : 0.0;
                    x = std::abs(p) + std::abs(q) + std::abs(r);
                    if (x == 0.0) continue;
                    p /= x; q /= x; r /= x;
                }
                s = std::sqrt(p * p + q * q + r * r);
                if (p < 0.0) s = -s;
                if (s != 0.0) {
                    if (k != m) H(k, k - 1) = -s * x;
                    else if (l != m) H(k, k - 1) = -H(k, k - 1);
                    p += s;
                    x = p / s;
                    y = q / s;
                    z = r / s;
                    q /= p;
                    r /= p;

                    for (int j = k; j < static_cast<int>(nn); ++j) {
                        p = H(k, j) + q * H(k + 1, j);
                        if (notlast) {
                            p += r * H(k + 2, j);
                            H(k + 2, j) -= p * z;
                        }
                        H(k, j) -= p * x;
                        H(k + 1, j) -= p * y;
                    }
                    for (int i = 0; i <= std::min(n, k + 3); ++i) {
                        p = x * H(i, k) + y * H(i, k + 1);
                        if (notlast) {
                            p += z * H(i, k + 2);
                            H(i, k + 2) -= p * r;
                        }
                        H(i, k) -= p;
                        H(i, k + 1) -= p * q;
                    }
                    for (std::size_t i = 0; i < nn; ++i) {
                        p = x * V(i, k) + y * V(i, k + 1);
                        if (notlast) {
                            p += z * V(i, k + 2);
                            V(i, k + 2) -= p * r;
                        }
                        V(i, k) -= p;
                        V(i, k + 1) -= p * q;
                    }
                }
            }
        }
    }

    // Extract eigenvalues directly from the quasi-upper-triangular Schur form H
    res.U = std::move(V);
    res.T = std::move(H);
    res.eigenvalues.clear();
    std::size_t i = 0;
    while (i < nn) {
        if (i + 1 < nn && std::abs(res.T(i + 1, i)) > 0.0) {
            const double a = res.T(i, i);
            const double b = res.T(i, i + 1);
            const double c = res.T(i + 1, i);
            const double d = res.T(i + 1, i + 1);
            const double tr = 0.5 * (a + d);
            const double disc = 0.25 * (a - d) * (a - d) + b * c;
            if (disc >= 0.0) {
                const double sd = std::sqrt(disc);
                res.eigenvalues.emplace_back(tr + sd, 0.0);
                res.eigenvalues.emplace_back(tr - sd, 0.0);
            } else {
                const double sd = std::sqrt(-disc);
                res.eigenvalues.emplace_back(tr, sd);
                res.eigenvalues.emplace_back(tr, -sd);
            }
            i += 2;
        } else {
            res.eigenvalues.emplace_back(res.T(i, i), 0.0);
            ++i;
        }
    }

    // Clean strict lower-subdiagonal noise in T
    for (std::size_t rIdx = 0; rIdx < nn; ++rIdx) {
        for (std::size_t cIdx = 0; cIdx < rIdx; ++cIdx) {
            if (cIdx + 1 < rIdx) {
                res.T(rIdx, cIdx) = 0.0;
            }
        }
    }

    return res;
}

std::vector<std::complex<double>> DenseLinAlg::francisQrEigen(const DenseMatrix& A) {
    return francisQrSchur(A).eigenvalues;
}

DenseMatrix DenseLinAlg::solveLyapunov(const DenseMatrix& A, const DenseMatrix& Q) {
    if (A.rows != A.cols || Q.rows != Q.cols || A.rows != Q.rows) {
        throw std::invalid_argument("solveLyapunov requires square A and Q of equal dimension");
    }
    const std::size_t n = A.rows;
    if (n == 0) return DenseMatrix(0, 0);
    if (n == 1) {
        const double denom = 2.0 * A(0, 0);
        if (denom == 0.0) {
            throw std::runtime_error("solveLyapunov singular 1x1 system");
        }
        return DenseMatrix(1, 1, -Q(0, 0) / denom);
    }

    // Solve A * X + X * A^T + Q = 0 via Bartels-Stewart:
    // Real Schur A = U * T * U^T -> T * Y + Y * T^T = -C, where C = U^T * Q * U, X = U * Y * U^T.
    // Note: solving T * Y + Y * T^T = -C backward from row/col n-1 down to 0 because T is upper quasi-triangular!
    const RealSchurResult schur = francisQrSchur(A);
    const DenseMatrix& U = schur.U;
    const DenseMatrix& T = schur.T;
    const DenseMatrix C = U.transpose().matmul(Q).matmul(U);

    // Block partition of quasi-upper-triangular T: 1x1 and 2x2 diagonal blocks
    std::vector<std::pair<std::size_t, std::size_t>> blocks;
    {
        std::size_t i = 0;
        while (i < n) {
            if (i + 1 < n && std::abs(T(i + 1, i)) > 0.0) {
                blocks.emplace_back(i, 2);
                i += 2;
            } else {
                blocks.emplace_back(i, 1);
                ++i;
            }
        }
    }

    DenseMatrix Y(n, n, 0.0);
    const std::size_t nb = blocks.size();
    for (std::size_t bi = nb; bi-- > 0;) {
        const auto [i0, szI] = blocks[bi];
        for (std::size_t bj = nb; bj-- > bi;) {
            const auto [j0, szJ] = blocks[bj];
            const std::size_t dim = szI * szJ;
            DenseMatrix sys(dim, dim, 0.0);
            std::vector<double> rhs(dim, 0.0);

            for (std::size_t a = 0; a < szI; ++a) {
                for (std::size_t b = 0; b < szJ; ++b) {
                    const std::size_t row = a * szJ + b;
                    double rVal = -C(i0 + a, j0 + b);
                    // Subtract sum_{k >= i0 + szI} T(i0+a, k) * Y(k, j0+b)
                    for (std::size_t k = i0 + szI; k < n; ++k) {
                        rVal -= T(i0 + a, k) * Y(k, j0 + b);
                    }
                    // Subtract sum_{l >= j0 + szJ} Y(i0+a, l) * T(j0+b, l)
                    for (std::size_t l = j0 + szJ; l < n; ++l) {
                        rVal -= Y(i0 + a, l) * T(j0 + b, l);
                    }
                    rhs[row] = rVal;

                    // T_{ii} * Y_{ij}
                    for (std::size_t ka = 0; ka < szI; ++ka) {
                        sys(row, ka * szJ + b) += T(i0 + a, i0 + ka);
                    }
                    // Y_{ij} * T_{jj}^T
                    for (std::size_t kb = 0; kb < szJ; ++kb) {
                        sys(row, a * szJ + kb) += T(j0 + b, j0 + kb);
                    }
                }
            }

            const std::vector<double> sol = solveLU(sys, rhs);
            for (std::size_t a = 0; a < szI; ++a) {
                for (std::size_t b = 0; b < szJ; ++b) {
                    const double val = sol[a * szJ + b];
                    Y(i0 + a, j0 + b) = val;
                    if (bi != bj) {
                        Y(j0 + b, i0 + a) = val;
                    }
                }
            }
        }
    }

    DenseMatrix X = U.matmul(Y).matmul(U.transpose());
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double sym = 0.5 * (X(i, j) + X(j, i));
            X(i, j) = sym;
            X(j, i) = sym;
        }
    }
    return X;
}

namespace {

double logGamma(double x) {
    return std::lgamma(x);
}

// Regularized lower incomplete gamma P(a, x)
double gammap(double a, double x) {
    if (x <= 0.0) return 0.0;
    if (x < a + 1.0) {
        double ap = a;
        double sum = 1.0 / a;
        double del = sum;
        for (int n = 1; n <= 200; ++n) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (std::abs(del) < std::abs(sum) * 1e-14) break;
        }
        return sum * std::exp(-x + a * std::log(x) - logGamma(a));
    } else {
        double b = x + 1.0 - a;
        double c = 1.0 / 1e-30;
        double d = 1.0 / b;
        double h = d;
        for (int i = 1; i <= 200; ++i) {
            const double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
            b += 2.0;
            d = an * d + b;
            if (std::abs(d) < 1e-30) d = 1e-30;
            c = b + an / c;
            if (std::abs(c) < 1e-30) c = 1e-30;
            d = 1.0 / d;
            const double del = d * c;
            h *= del;
            if (std::abs(del - 1.0) < 1e-14) break;
        }
        return 1.0 - std::exp(-x + a * std::log(x) - logGamma(a)) * h;
    }
}

} // namespace

double DenseLinAlg::chi2Quantile(double p, int df) {
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    if (df <= 0) return 0.0;

    const double a = 0.5 * static_cast<double>(df);
    double lo = 0.0;
    double hi = std::max(10.0, 2.0 * static_cast<double>(df) + 40.0);
    while (gammap(a, 0.5 * hi) < p) {
        hi *= 2.0;
    }
    for (int iter = 0; iter < 80; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (gammap(a, 0.5 * mid) < p) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

} // namespace bng::analysis
