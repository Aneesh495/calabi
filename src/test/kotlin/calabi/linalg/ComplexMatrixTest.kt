package calabi.linalg

import calabi.algebra.Complex
import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class ComplexMatrixTest {

    @Test
    fun testBasicMultiplicationAndAdjoint() {
        val a = ComplexMatrix(2, 2)
        a.set(0, 0, Complex(1.0, 2.0))
        a.set(0, 1, Complex(3.0, 0.0))
        a.set(1, 0, Complex(0.0, -1.0))
        a.set(1, 1, Complex(2.0, 1.0))

        val adj = a.conjugateTranspose()
        assertEquals(Complex(1.0, -2.0), adj[0, 0])
        assertEquals(Complex(0.0, 1.0), adj[0, 1])
        assertEquals(Complex(3.0, 0.0), adj[1, 0])
        assertEquals(Complex(2.0, -1.0), adj[1, 1])

        // Verify trace
        assertEquals(Complex(3.0, 3.0), a.trace())

        // Product A * I = A
        val id = ComplexMatrix.identity(2)
        val prod = a * id
        for (i in 0..1) {
            for (j in 0..1) {
                assertTrue(a[i, j].isCloseTo(prod[i, j], 1e-12))
            }
        }
    }

    @Test
    fun testCholeskyFactorizationAndInverse() {
        // Construct a strictly positive-definite 3x3 Hermitian matrix: A = B * B^dagger + 2 * I
        val b = ComplexMatrix(3, 3)
        b.set(0, 0, Complex(2.0, 1.0))
        b.set(0, 1, Complex(1.0, -1.0))
        b.set(0, 2, Complex(0.0, 3.0))
        b.set(1, 0, Complex(-1.0, 2.0))
        b.set(1, 1, Complex(3.0, 0.0))
        b.set(1, 2, Complex(1.0, 1.0))
        b.set(2, 0, Complex(0.0, 1.0))
        b.set(2, 1, Complex(2.0, -1.0))
        b.set(2, 2, Complex(4.0, 0.0))

        val a = (b * b.conjugateTranspose()) + (ComplexMatrix.identity(3) * 2.0)
        assertTrue(a.isHermitian())

        val cholesky = Cholesky.factorize(a)
        val l = cholesky.lMatrix

        // Verify L is lower triangular
        for (i in 0..2) {
            for (j in (i + 1)..2) {
                assertTrue(l[i, j].isZero(1e-14))
            }
            assertTrue(l[i, i].re > 0.0)
            assertTrue(l[i, i].isReal(1e-14))
        }

        // Verify L * L^dagger = A
        val reconstructed = l * l.conjugateTranspose()
        for (i in 0..2) {
            for (j in 0..2) {
                assertTrue(
                    a[i, j].isCloseTo(reconstructed[i, j], 1e-10),
                    "Cholesky reconstruction mismatch at ($i, $j): ${a[i, j]} != ${reconstructed[i, j]}"
                )
            }
        }

        // Verify A * A^{-1} = I
        val inv = cholesky.inverse()
        val prodId = a * inv
        val id3 = ComplexMatrix.identity(3)
        for (i in 0..2) {
            for (j in 0..2) {
                assertTrue(
                    id3[i, j].isCloseTo(prodId[i, j], 1e-10),
                    "Matrix inversion check failed at ($i, $j): ${prodId[i, j]}"
                )
            }
        }
    }

    @Test
    fun testQRFactorization() {
        val a = ComplexMatrix(3, 2)
        a.set(0, 0, Complex(1.0, 1.0))
        a.set(0, 1, Complex(0.0, 2.0))
        a.set(1, 0, Complex(2.0, 0.0))
        a.set(1, 1, Complex(1.0, -1.0))
        a.set(2, 0, Complex(-1.0, 1.0))
        a.set(2, 1, Complex(3.0, 0.0))

        val qr = QRFactorization.factorize(a)
        val q = qr.q
        val r = qr.r

        // Verify Q^dagger * Q = I_2
        val qdq = q.conjugateTranspose() * q
        val id2 = ComplexMatrix.identity(2)
        for (i in 0..1) {
            for (j in 0..1) {
                assertTrue(id2[i, j].isCloseTo(qdq[i, j], 1e-12))
            }
        }

        // Verify Q * R = A
        val reconstructed = q * r
        for (i in 0..2) {
            for (j in 0..1) {
                assertTrue(a[i, j].isCloseTo(reconstructed[i, j], 1e-12))
            }
        }
    }

    @Test
    fun qrRetainsOrthogonalityForNearlyDependentColumns() {
        for (scale in doubleArrayOf(1.0, 1e-150, 1e150)) {
            for (epsilon in doubleArrayOf(1e-8, 1e-10, 1e-12)) {
                val a = ComplexMatrix(3, 2)
                for (i in 0 until 3) {
                    a.set(i, 0, scale, 0.0)
                    a.set(i, 1, scale * (if (i == 2) 1.0 + epsilon else 1.0), 0.0)
                }
                val qr = QRFactorization.factorize(a)
                val gram = qr.q.conjugateTranspose() * qr.q
                val reconstructed = qr.q * qr.r
                assertTrue(kotlin.math.abs(gram.getRe(0, 1)) < 1e-12,
                    "lost orthogonality at scale=$scale epsilon=$epsilon: ${gram[0, 1]}")
                assertEquals(1.0, gram.getRe(0, 0), 1e-12)
                assertEquals(1.0, gram.getRe(1, 1), 1e-12)
                for (i in 0 until 3) for (j in 0 until 2) {
                    assertEquals(a.getRe(i, j) / scale, reconstructed.getRe(i, j) / scale, 1e-12)
                    assertEquals(0.0, reconstructed.getIm(i, j), 0.0)
                }
            }
        }
    }

    @Test
    fun qrReprojectionRetainsComplexPhaseAndRejectsDependentColumns() {
        val a = ComplexMatrix(3, 2)
        val scale = 1e100
        for (i in 0 until 3) {
            val re = scale
            val im = scale * (i - 1.0)
            a.set(i, 0, re, im)
            a.set(i, 1, re * 2.0 - im * 0.5 + (if (i == 2) scale * 1e-10 else 0.0),
                im * 2.0 + re * 0.5)
        }
        val qr = QRFactorization.factorize(a)
        val gram = qr.q.conjugateTranspose() * qr.q
        assertTrue(kotlin.math.hypot(gram.getRe(0, 1), gram.getIm(0, 1)) < 1e-12)
        val reconstructed = qr.q * qr.r
        for (i in 0 until 3) for (j in 0 until 2) {
            assertEquals(a.getRe(i, j) / scale, reconstructed.getRe(i, j) / scale, 1e-12)
            assertEquals(a.getIm(i, j) / scale, reconstructed.getIm(i, j) / scale, 1e-12)
        }
        for (i in 0 until 3) a.set(i, 1, a.getRe(i, 0), a.getIm(i, 0))
        kotlin.test.assertFailsWith<IllegalArgumentException> { QRFactorization.factorize(a) }
    }
}
