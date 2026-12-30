package calabi.linalg

import kotlin.math.hypot

/**
 * QRFactorization computes A = Q * R for an m x n complex matrix (m >= n)
 * via Modified Gram-Schmidt orthogonalization.
 *
 * Q is an m x n matrix with orthonormal columns: Q^dagger * Q = I_n.
 * R is an n x n upper-triangular matrix with non-negative real diagonal entries.
 */
class QRFactorization(
    val q: ComplexMatrix,
    val r: ComplexMatrix
) {
    val m: Int = q.rows
    val n: Int = q.cols

    companion object {
        fun factorize(a: ComplexMatrix): QRFactorization {
            val m = a.rows
            val n = a.cols
            require(m >= n) { "QR factorization requires rows >= cols: $m < $n" }

            val q = a.copy()
            val r = ComplexMatrix.zeros(n, n)
            fun columnNorm(matrix: ComplexMatrix, col: Int): Double {
                var value = 0.0
                for (i in 0 until m) {
                    value = hypot(value, matrix.getRe(i, col))
                    value = hypot(value, matrix.getIm(i, col))
                }
                return value
            }
            fun subtractProjection(k: Int, j: Int, accumulate: Boolean) {
                // Compute inner product <q_k, q_j> = sum_i bar(q_{i,k}) * q_{i,j}
                var innerRe = 0.0
                var innerIm = 0.0
                for (i in 0 until m) {
                    val qkRe = q.getRe(i, k)
                    val qkIm = -q.getIm(i, k) // conjugate
                    val qjRe = q.getRe(i, j)
                    val qjIm = q.getIm(i, j)

                    innerRe += (qkRe * qjRe - qkIm * qjIm)
                    innerIm += (qkRe * qjIm + qkIm * qjRe)
                }

                if (accumulate) {
                    r.set(k, j, r.getRe(k, j) + innerRe, r.getIm(k, j) + innerIm)
                } else {
                    r.set(k, j, innerRe, innerIm)
                }

                // q_j = q_j - r_{k,j} * q_k
                for (i in 0 until m) {
                    val qkRe = q.getRe(i, k)
                    val qkIm = q.getIm(i, k)

                    val subRe = innerRe * qkRe - innerIm * qkIm
                    val subIm = innerRe * qkIm + innerIm * qkRe

                    val curRe = q.getRe(i, j) - subRe
                    val curIm = q.getIm(i, j) - subIm
                    q.set(i, j, curRe, curIm)
                }
            }
            val originalNorms = DoubleArray(n) { columnNorm(a, it) }

            for (k in 0 until n) {
                // A scaled norm avoids both overflow and underflow. Judge
                // numerical rank relative to this column's original norm.
                var rkk = columnNorm(q, k)
                // Significant loss of norm signals possible cancellation
                // in the first Gram-Schmidt pass. Reproject the residual
                // before normalization, accumulating the corrections in R.
                if (k > 0 && rkk.isFinite() && originalNorms[k].isFinite() &&
                    originalNorms[k] > 0.0 && rkk / originalNorms[k] < 0.5) {
                    for (previous in 0 until k) subtractProjection(previous, k, true)
                    rkk = columnNorm(q, k)
                }
                require(rkk.isFinite() && originalNorms[k].isFinite() &&
                    rkk > 0.0 && rkk / originalNorms[k] > 1e-15) {
                    "Matrix does not have finite full column rank at column $k"
                }
                r.set(k, k, rkk, 0.0)

                // Normalize column k
                for (i in 0 until m) {
                    val re = q.getRe(i, k) / rkk
                    val im = q.getIm(i, k) / rkk
                    q.set(i, k, re, im)
                }

                // Orthogonalize remaining columns against normalized column k
                for (j in (k + 1) until n) {
                    subtractProjection(k, j, false)
                }
            }

            return QRFactorization(q, r)
        }
    }
}
