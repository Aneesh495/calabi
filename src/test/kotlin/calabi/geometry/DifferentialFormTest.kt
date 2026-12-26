package calabi.geometry

import calabi.algebra.Complex
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class DifferentialFormTest {
    @Test
    fun basisMasksRejectUnrepresentableAndOutOfDimensionCoordinates() {
        assertThrows<IllegalArgumentException> { FormBasisIndex(Int.MIN_VALUE, 0) }
        assertThrows<IllegalArgumentException> { FormBasisIndex.maskToIndices(Int.MIN_VALUE) }
        assertThrows<IllegalArgumentException> { FormBasisIndex.wedgeMasks(0, Int.MIN_VALUE) }
        assertThrows<IllegalArgumentException> { DifferentialForm.zero(32) }
        assertThrows<IllegalArgumentException> {
            DifferentialForm(2, 1, 0, mapOf(FormBasisIndex(4, 0) to Complex.ONE))
        }
        val top = DifferentialForm.dz(31, 30)
        assertEquals(listOf(30), FormBasisIndex.maskToIndices(top.components.keys.single().holomorphicMask))
        assertEquals(0, DifferentialForm.scalar(0, Complex.ONE).manifoldDimension)
    }


    @Test
    fun canonicalWedgeOrientationMatchesDirectInversions() {
        // Every pair of disjoint subsets of eight basis coordinates.
        // Count the inversion pairs independently from the native bit masks.
        for (a in 0 until 256) for (b in 0 until 256) {
            if ((a and b) != 0) {
                assertEquals(null, FormBasisIndex.wedgeMasks(a, b))
                continue
            }
            val aa = (0 until 8).filter { (a and (1 shl it)) != 0 }
            val bb = (0 until 8).filter { (b and (1 shl it)) != 0 }
            val inversions = aa.sumOf { x -> bb.count { y -> x > y } }
            val sign = if (inversions % 2 == 0) 1 else -1
            assertEquals(Pair(sign, a or b), FormBasisIndex.wedgeMasks(a, b))
        }
        val dz0 = DifferentialForm.dz(3, 0)
        val dz1 = DifferentialForm.dz(3, 1)
        val basis = FormBasisIndex(3, 0)
        assertTrue(dz0.wedge(dz1).components.getValue(basis).isCloseTo(Complex.ONE, 1e-15))
        assertTrue(dz1.wedge(dz0).components.getValue(basis).isCloseTo(-Complex.ONE, 1e-15))
    }

    @Test
    fun testWedgeAntisymmetry() {
        val dz0 = DifferentialForm.dz(4, 0)
        val dz1 = DifferentialForm.dz(4, 1)

        val w01 = dz0.wedge(dz1)
        val w10 = dz1.wedge(dz0)

        // dz0 ^ dz1 = - dz1 ^ dz0
        val sum = w01 + w10
        assertTrue(sum.components.isEmpty(), "Wedge product of 1-forms must be antisymmetric: sum=$sum")

        // dz0 ^ dz0 = 0
        val w00 = dz0.wedge(dz0)
        assertTrue(w00.components.isEmpty(), "Self-wedge of 1-form must be zero")
    }

    @Test
    fun testAssociativityOfWedgeProduct() {
        val dz0 = DifferentialForm.dz(4, 0)
        val dz1 = DifferentialForm.dz(4, 1)
        val dz2 = DifferentialForm.dz(4, 2)

        val wA = (dz0.wedge(dz1)).wedge(dz2)
        val wB = dz0.wedge(dz1.wedge(dz2))

        val diff = wA - wB
        assertTrue(diff.components.isEmpty(), "Wedge product must be associative")
    }

    @Test
    fun testStandardKahlerForm() {
        val kahler = DifferentialForm.standardKahlerForm(3)
        assertEquals(1, kahler.p)
        assertEquals(1, kahler.q)
        assertEquals(3, kahler.components.size)

        // Kahler form is real: bar(omega) = omega
        val conj = kahler.conj()
        for ((basis, coeff) in kahler.components) {
            val conjCoeff = conj.components[basis] ?: Complex.ZERO
            assertTrue(coeff.isCloseTo(conjCoeff, 1e-14), "Kahler form must be real")
        }
    }
}
