package calabi.linalg

import calabi.algebra.Complex
import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class EigensolverTest {

    @Test
    fun testLanczosDiagonalMatrixEigenvalues() {
        // Known diagonal matrix with eigenvalues 1.0, 3.0, 7.0, 15.0
        val n = 4
        val diag = doubleArrayOf(1.0, 3.0, 7.0, 15.0)
        val mat = ComplexMatrix(n, n)
        for (i in 0 until n) {
            mat.set(i, i, diag[i], 0.0)
        }

        val solver = LanczosEigensolver(mat)
        val computed = solver.computeEigenvalues(steps = 4)

        assertEquals(n, computed.size)
        // Verify minimum and maximum match
        assertEquals(1.0, computed.first(), 1e-6)
        assertEquals(15.0, computed.last(), 1e-6)
    }

    @Test
    fun testHermitianMatrixSpectralBounds() {
        val mat = ComplexMatrix(3, 3)
        mat.set(0, 0, 5.0, 0.0)
        mat.set(0, 1, 1.0, 1.0)
        mat.set(0, 2, 0.0, 2.0)
        mat.set(1, 0, 1.0, -1.0)
        mat.set(1, 1, 8.0, 0.0)
        mat.set(1, 2, -1.0, 0.0)
        mat.set(2, 0, 0.0, -2.0)
        mat.set(2, 1, -1.0, 0.0)
        mat.set(2, 2, 3.0, 0.0)

        assertTrue(mat.isHermitian())

        val solver = LanczosEigensolver(mat)
        val evs = solver.computeEigenvalues(steps = 3)

        // All eigenvalues of a Hermitian matrix are real numbers
        // Trace = sum of eigenvalues = 5 + 8 + 3 = 16
        val trace = evs.sum()
        assertEquals(16.0, trace, 1e-4)
    }

    @Test
    fun tinyHermitianSpectrumRetainsBothEigenvalues() {
        for (scale in doubleArrayOf(1e-20, 1e-100, 1e-200)) {
            val matrix = ComplexMatrix(2, 2)
            matrix.set(0, 1, scale, 0.0)
            matrix.set(1, 0, scale, 0.0)
            val values = LanczosEigensolver(matrix).computeEigenvalues(2)
            assertEquals(2, values.size, "scale=$scale")
            assertEquals(-1.0, values[0] / scale, 1e-10)
            assertEquals(1.0, values[1] / scale, 1e-10)
        }
    }

    @Test
    fun sparseLanczosProductPreservesLiteralRowOrderAndExceptionalFallback() {
        val rng = kotlin.random.Random(20261229)
        for (n in 4..35) {
            val matrix = ComplexMatrix(n, n)
            for (i in 0 until n) {
                matrix.set(i, i, rng.nextDouble(-8.0, 8.0), 0.0)
                if (i + 1 < n && i % 3 == 0) {
                    val re = rng.nextDouble(-4.0, 4.0)
                    val im = rng.nextDouble(-4.0, 4.0)
                    matrix.set(i, i + 1, re, im)
                    matrix.set(i + 1, i, re, -im)
                }
            }
            val product = prepareLanczosProduct(matrix, 4)
            val literal = LanczosProduct(matrix, product.scale, null)
            val vector = DoubleArray(2 * n) { rng.nextDouble(-1.0, 1.0) }
            val expected = DoubleArray(2 * n)
            val actual = DoubleArray(2 * n)
            literal.multiply(vector, expected)
            product.multiply(vector, actual)
            assertTrue(expected.contentEquals(actual), "ordered row sum n=$n")
            vector[0] = Double.POSITIVE_INFINITY
            literal.multiply(vector, expected)
            product.multiply(vector, actual)
            assertTrue(expected.contentEquals(actual), "exceptional fallback n=$n")
        }

        val n = 512
        val diagonal = ComplexMatrix(n, n)
        for (i in 0 until n) diagonal.set(i, i, i + 1.0, 0.0)
        val sparse = prepareLanczosProduct(diagonal, 16)
        assertEquals(n, sparse.termsPerProduct)
        assertEquals(n * n, prepareLanczosProduct(diagonal, 1).termsPerProduct)
        val dense = ComplexMatrix(9, 9)
        for (i in 0 until 9) for (j in 0 until 9) dense.set(i, j, 1.0, 0.0)
        assertEquals(81, prepareLanczosProduct(dense, 8).termsPerProduct)
        val vector = DoubleArray(2 * n) { if (it % 2 == 0) 1.0 else 0.0 }
        val output = DoubleArray(2 * n)
        sparse.multiply(vector, output)
        for (i in 0 until n) assertEquals((i + 1.0) / n, output[2 * i], 0.0)
        println("Native Lanczos structural work: ${n*n} literal terms -> ${sparse.termsPerProduct} supported per multiply")
    }

    @Test
    fun sparseLanczosRecurrenceRetainsDiagonalSpectrum() {
        val matrix = ComplexMatrix(8, 8)
        for (i in 0 until 8) matrix.set(i, i, (i + 1.0) * 2.0, 0.0)
        val results = LanczosEigensolver(matrix).computeEigenvalues(8)
        assertEquals(8, results.size)
        for (i in results.indices) assertEquals((i + 1.0) * 2.0, results[i], 1e-8)
    }

    @Test
    fun implicitQrResolvesRepresentableNearLimitEigenvalues() {
        val solver = LanczosEigensolver(ComplexMatrix(2, 2))
        val values = solver.tridiagonalEigenvalues(
            doubleArrayOf(1e308, 1e308), doubleArrayOf(5e307)
        )
        assertEquals(0.5, values[0] / 1e308, 1e-12)
        assertEquals(1.5, values[1] / 1e308, 1e-12)
        val disconnected = solver.tridiagonalEigenvalues(
            doubleArrayOf(1e308, 1e308, 1e-200), doubleArrayOf(5e307, 0.0)
        )
        assertEquals(1e-200, disconnected[0], 0.0)
        assertEquals(0.5, disconnected[1] / 1e308, 1e-12)
        assertEquals(1.5, disconnected[2] / 1e308, 1e-12)
    }
}
