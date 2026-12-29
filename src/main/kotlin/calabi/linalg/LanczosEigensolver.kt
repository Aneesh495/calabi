package calabi.linalg

import calabi.algebra.Complex
import kotlin.math.abs
import kotlin.math.sqrt
import kotlin.random.Random

/**
 * Internal per-solve matrix-vector plan. A sparse row keeps increasing column
 * order and the exact divisions used by the original normalized recurrence.
 * Rebuilt for each solve because ComplexMatrix is mutable.
 */
internal class LanczosProduct(
    private val matrix: ComplexMatrix,
    val scale: Double,
    sparseTerms: Int?
) {
    private val rowOffsets = sparseTerms?.let { IntArray(matrix.rows + 1) }
    private val columns = sparseTerms?.let { IntArray(it) }
    private val coefficients = sparseTerms?.let { DoubleArray(2 * it) }
    val termsPerProduct = sparseTerms ?: matrix.rows * matrix.cols

    init {
        if (rowOffsets != null && columns != null && coefficients != null) {
            var position = 0
            for (r in 0 until matrix.rows) {
                for (c in 0 until matrix.cols) {
                    val re = matrix.getRe(r, c)
                    val im = matrix.getIm(r, c)
                    if (re != 0.0 || im != 0.0) {
                        columns[position] = c
                        coefficients[2 * position] = re / scale
                        coefficients[2 * position + 1] = im / scale
                        position++
                    }
                }
                rowOffsets[r + 1] = position
            }
        }
    }

    fun multiply(vector: DoubleArray, output: DoubleArray) {
        // Zero times NaN/Inf is not zero in IEEE arithmetic, so retain the
        // literal dense path if the input vector is exceptional.
        val offsets = rowOffsets
        val indices = columns
        val values = coefficients
        if (offsets != null && indices != null && values != null && vector.all { it.isFinite() }) {
            for (r in 0 until matrix.rows) {
                var sumRe = 0.0
                var sumIm = 0.0
                for (k in offsets[r] until offsets[r + 1]) {
                    val c = indices[k]
                    val aRe = values[2 * k]
                    val aIm = values[2 * k + 1]
                    val vRe = vector[2 * c]
                    val vIm = vector[2 * c + 1]
                    sumRe += (aRe * vRe - aIm * vIm)
                    sumIm += (aRe * vIm + aIm * vRe)
                }
                output[2 * r] = sumRe
                output[2 * r + 1] = sumIm
            }
            return
        }
        for (r in 0 until matrix.rows) {
            var sumRe = 0.0
            var sumIm = 0.0
            for (c in 0 until matrix.cols) {
                val aRe = matrix.getRe(r, c) / scale
                val aIm = matrix.getIm(r, c) / scale
                val vRe = vector[2 * c]
                val vIm = vector[2 * c + 1]
                sumRe += (aRe * vRe - aIm * vIm)
                sumIm += (aRe * vIm + aIm * vRe)
            }
            output[2 * r] = sumRe
            output[2 * r + 1] = sumIm
        }
    }
}

internal fun prepareLanczosProduct(matrix: ComplexMatrix, steps: Int): LanczosProduct {
    var scale = 0.0
    var nonzero = 0
    for (r in 0 until matrix.rows) for (c in 0 until matrix.cols) {
        val re = matrix.getRe(r, c)
        val im = matrix.getIm(r, c)
        scale = maxOf(scale, abs(re), abs(im))
        if (re != 0.0 || im != 0.0) nonzero++
    }
    if (scale == 0.0) scale = 1.0
    val entries = matrix.rows.toLong() * matrix.cols
    // At least two products and at most a quarter of the dense pair count:
    // otherwise avoid the extra index/normalization storage and scan.
    val sparseTerms = if (steps >= 2 && scale.isFinite() && nonzero.toLong() * 4 <= entries) nonzero else null
    return LanczosProduct(matrix, scale, sparseTerms)
}

/**
 * LanczosEigensolver computes the extreme eigenvalues and eigenvectors of an n x n
 * Hermitian matrix A using the iterative Lanczos algorithm.
 */
class LanczosEigensolver(
    val matrix: ComplexMatrix
) {
    val n: Int = matrix.rows

    init {
        require(matrix.rows == matrix.cols) { "Eigensolver requires a square matrix: ${matrix.rows} x ${matrix.cols}" }
    }

    /**
     * Executes m steps of the Lanczos tridiagonalization algorithm.
     * Returns the diagonal elements alpha and off-diagonal elements beta of the tridiagonal matrix T.
     */
    fun tridiagonalize(maxSteps: Int, random: Random = Random(42)): Pair<DoubleArray, DoubleArray> {
        val m = maxSteps.coerceAtMost(n)
        // The prepared product retains the old dimensionless recurrence and
        // uses sparse support only when repeated matvecs can amortize it.
        val product = prepareLanczosProduct(matrix, m)
        val matrixScale = product.scale
        val alpha = DoubleArray(m)
        val beta = DoubleArray(m - 1)

        // Random initial normalized complex vector v_1
        var vPrev = DoubleArray(n * 2)
        val vCurrent = DoubleArray(n * 2)

        var normSq = 0.0
        for (i in 0 until (n * 2)) {
            val r = random.nextDouble() - 0.5
            vCurrent[i] = r
            normSq += r * r
        }
        val norm = sqrt(normSq)
        for (i in 0 until (n * 2)) {
            vCurrent[i] /= norm
        }

        val vNext = DoubleArray(n * 2)

        for (j in 0 until m) {
            // Compute w = A * vCurrent from the same ordered row sums.
            product.multiply(vCurrent, vNext)

            // alpha_j = <vCurrent, w> = sum_i bar(vCurrent_i) * w_i
            var alph = 0.0
            for (i in 0 until n) {
                val vRe = vCurrent[i * 2]
                val vIm = -vCurrent[i * 2 + 1]
                val wRe = vNext[i * 2]
                val wIm = vNext[i * 2 + 1]
                alph += (vRe * wRe - vIm * wIm)
            }
            alpha[j] = alph

            // w = w - alpha_j * vCurrent - beta_{j-1} * vPrev
            val bPrev = if (j > 0) beta[j - 1] else 0.0
            for (i in 0 until (n * 2)) {
                vNext[i] -= (alph * vCurrent[i] + bPrev * vPrev[i])
            }

            if (j < m - 1) {
                var bNormSq = 0.0
                for (i in 0 until (n * 2)) {
                    bNormSq += vNext[i] * vNext[i]
                }
                val bet = sqrt(bNormSq)
                beta[j] = bet

                if (bet < 1e-13) {
                    return Pair(alpha.copyOf(j + 1).map { it * matrixScale }.toDoubleArray(),
                        beta.copyOf(j).map { it * matrixScale }.toDoubleArray())
                }

                for (i in 0 until (n * 2)) {
                    vPrev[i] = vCurrent[i]
                    vCurrent[i] = vNext[i] / bet
                }
            }
        }

        return Pair(alpha.map { it * matrixScale }.toDoubleArray(),
            beta.map { it * matrixScale }.toDoubleArray())
    }

    /**
     * Computes the eigenvalues of the symmetric tridiagonal matrix T(alpha, beta)
     * using the implicit symmetric QR algorithm with Wilkinson shifts.
     */
    fun tridiagonalEigenvalues(alpha: DoubleArray, beta: DoubleArray): DoubleArray {
        val spectrum = DoubleArray(alpha.size)
        var start = 0
        while (start < alpha.size) {
            // Exact uncoupled blocks have independent spectra. In particular,
            // a small isolated eigenvalue must not disappear when a separate
            // block has near-maximum magnitude.
            var end = start + 1
            while (end < alpha.size && beta[end - 1] != 0.0) end++
            if (end == start + 1) {
                spectrum[start] = alpha[start]
            } else {
                val diagonal = alpha.copyOfRange(start, end)
                val off = beta.copyOfRange(start, end - 1)
                var magnitude = 0.0
                for (v in diagonal) magnitude = maxOf(magnitude, abs(v))
                for (v in off) magnitude = maxOf(magnitude, abs(v))
                // Work in dimensionless coordinates before QR's sums,
                // differences and shift denominators can overflow/underflow.
                // Ordinary scales retain the original arithmetic.
                val scale = if (magnitude.isFinite() && magnitude > 0.0 &&
                    (magnitude > 1e150 || magnitude < 1e-150)) magnitude else 1.0
                if (scale != 1.0) {
                    for (i in diagonal.indices) diagonal[i] /= scale
                    for (i in off.indices) off[i] /= scale
                }
                val values = solveTridiagonalBlock(diagonal, off)
                for (i in values.indices) spectrum[start + i] = values[i] * scale
            }
            start = end
        }
        spectrum.sort()
        return spectrum
    }

    private fun solveTridiagonalBlock(alpha: DoubleArray, beta: DoubleArray): DoubleArray {
        val k = alpha.size
        val d = alpha.clone()
        val e = DoubleArray(k)
        for (i in 0 until (k - 1)) {
            e[i] = beta[i]
        }

        for (l in 0 until k) {
            var iter = 0
            while (true) {
                var m = l
                while (m < k - 1) {
                    val dd = abs(d[m]) + abs(d[m + 1])
                    if (abs(e[m]) <= 1e-15 * dd) break
                    m++
                }
                if (m == l) break
                require(iter++ < 100) { "Too many iterations in tridiagonal QR algorithm" }

                var g = (d[l + 1] - d[l]) / (2.0 * e[l])
                var r = kotlin.math.hypot(g, 1.0)
                g = d[m] - d[l] + e[l] / (g + kotlin.math.sign(if (g == 0.0) 1.0 else g) * r)
                var s = 1.0
                var c = 1.0
                var p = 0.0

                var brokenEarly = false
                for (i in (m - 1) downTo l) {
                    var f = s * e[i]
                    val b = c * e[i]
                    r = kotlin.math.hypot(f, g)
                    e[i + 1] = r
                    if (r == 0.0) {
                        d[i + 1] -= p
                        e[m] = 0.0
                        brokenEarly = true
                        break
                    }
                    s = f / r
                    c = g / r
                    g = d[i + 1] - p
                    r = (d[i] - g) * s + 2.0 * c * b
                    p = s * r
                    d[i + 1] = g + p
                    g = c * r - b
                }
                if (brokenEarly) continue
                d[l] -= p
                e[l] = g
                e[m] = 0.0
            }
        }

        d.sort()
        return d
    }

    /**
     * Computes the eigenvalues of the Hermitian matrix using Lanczos.
     */
    fun computeEigenvalues(steps: Int = 30): DoubleArray {
        val (alpha, beta) = tridiagonalize(steps)
        return tridiagonalEigenvalues(alpha, beta)
    }
}
