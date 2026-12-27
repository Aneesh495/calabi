package calabi.algebra

import calabi.metric.MonomialBasis
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class MultiIndexOrderingTest {
    @Test
    fun polynomialRingArityIsExplicitEvenForEmptyTerms() {
        assertThrows<IllegalArgumentException> { Polynomial(-1, emptyMap()) }
        assertThrows<IllegalArgumentException> { Polynomial(1, mapOf(MultiIndex.of(0, 1) to Complex.ONE)) }
        val zero = Polynomial.zero(0)
        assertThrows<IllegalArgumentException> { zero.gradient(listOf(Complex.ONE)) }
        assertThrows<IllegalArgumentException> { zero.hessian(listOf(Complex.ONE)) }
        assertThrows<IllegalArgumentException> { zero.partialDerivative(0) }
        val mono = Monomial(Complex.ONE, MultiIndex.of(1))
        assertThrows<IllegalArgumentException> { mono.evaluate(listOf(Complex.ONE, Complex.ONE)) }
        assertEquals(emptyList<Complex>(), zero.gradient(emptyList()))
    }

    @Test
    fun primitiveSectionEvaluationRequiresTheSameProjectiveSpaceAndDistinctBuffers() {
        val basis = MonomialBasis(1, 2)
        val valid = HomogeneousPoint(listOf(Complex(1.0, 2.0), Complex(3.0, -1.0)))
        val wrong = HomogeneousPoint.ofDoubles(1.0, 2.0, 3.0)
        assertThrows<IllegalArgumentException> { basis.evaluateAll(wrong) }
        val re = DoubleArray(basis.size) { -99.0 }
        val im = DoubleArray(basis.size) { -99.0 }
        assertThrows<IllegalArgumentException> { basis.evaluateAllPrimitive(wrong, re, im) }
        assertThrows<IllegalArgumentException> { basis.evaluateAllPrimitive(valid, re, DoubleArray(1)) }
        assertThrows<IllegalArgumentException> { basis.evaluateAllPrimitive(valid, re, re) }
        assertTrue(re.all { it == -99.0 } && im.all { it == -99.0 })
        basis.evaluateAllPrimitive(valid, re, im)
        val expected = basis.evaluateAll(valid)
        assertEquals(expected.map { it.re }, re.toList())
        assertEquals(expected.map { it.im }, im.toList())
    }

    @Test
    fun fermatDegreeZeroCombinesEqualMonomials() {
        for (n in 1..6) {
            val p = Polynomial.fermat(n, 0)
            assertEquals(mapOf(MultiIndex(IntArray(n)) to Complex.ofReal(n.toDouble())), p.terms)
            assertEquals(Complex.ofReal(n.toDouble()), p.evaluate(List(n) { Complex.ONE }))
            assertEquals(n, Polynomial.fermat(n, 2).terms.size)
        }
        assertEquals(Polynomial.zero(0), Polynomial.fermat(0, 0))
        assertThrows<IllegalArgumentException> { Polynomial.fermat(-1, 0) }
        assertThrows<IllegalArgumentException> { Polynomial.fermat(0, -1) }
    }
    @Test
    fun mixedArityHasTotalOrderConsistentWithEquality() {
        val vectors = listOf(
            MultiIndex.of(), MultiIndex.of(0), MultiIndex.of(0, 0),
            MultiIndex.of(1), MultiIndex.of(1, 0), MultiIndex.of(0, 1),
            MultiIndex.of(0, 0, 1), MultiIndex.of(1, 1), MultiIndex.of(2)
        )
        for (a in vectors) {
            for (b in vectors) {
                val ab = a.compareTo(b)
                val ba = b.compareTo(a)
                assertEquals(ab.compareTo(0), -ba.compareTo(0))
                assertEquals(a == b, ab == 0)
                for (c in vectors) {
                    if (ab <= 0 && b <= c) assertTrue(a <= c)
                }
            }
        }
        assertEquals(vectors.size, vectors.toSortedSet().size)
        // Preserve the graded reverse lexicographic order within a fixed arity.
        assertTrue(MultiIndex.of(0, 1) < MultiIndex.of(1, 0))
        assertTrue(MultiIndex.of(1, 0) < MultiIndex.of(0, 2))
    }
    @Test
    fun boundaryDegreeAndZeroVariableRingAreExplicit() {
        val max = MultiIndex.of(Int.MAX_VALUE, 0)
        assertEquals(Int.MAX_VALUE, max.totalDegree)
        assertTrue(max > MultiIndex.of(Int.MAX_VALUE - 1, 0))
        assertThrows<IllegalArgumentException> { MultiIndex.of(Int.MAX_VALUE, 1) }
        assertThrows<IllegalArgumentException> { MultiIndex.generateDegreeBasis(-1, 1) }
        assertThrows<IllegalArgumentException> { MultiIndex.generateDegreeBasis(1, -1) }
        assertEquals(listOf(MultiIndex.of()), MultiIndex.generateDegreeBasis(0, 0))
        assertEquals(emptyList<MultiIndex>(), MultiIndex.generateDegreeBasis(0, 1))
        val a = Polynomial.monomial(Complex.ONE, max)
        val b = Polynomial.monomial(Complex.ONE, MultiIndex.of(1, 0))
        assertThrows<ArithmeticException> { a * b }
    }
    @Test
    fun exponentSnapshotsPreserveMathematicalMapKeysAndDegree() {
        val input = intArrayOf(2, 1)
        val key = MultiIndex(input)
        val expected = MultiIndex.of(2, 1)
        val map = hashMapOf(key to 7)
        input[0] = 9
        key.exponents[1] = 8
        val (snapshot) = key
        snapshot[0] = -1
        assertEquals(expected, key)
        assertEquals(3, key.totalDegree)
        assertEquals(0, key.compareTo(expected))
        assertEquals(7, map[expected])
        assertEquals(MultiIndex.of(1, 1), key.derive(0)?.second)
        val replacement = intArrayOf(4, 0)
        val copied = key.copy(exponents = replacement)
        replacement[0] = 1
        assertEquals(MultiIndex.of(4, 0), copied)
        assertEquals(expected, key.copy())
    }
    @Test
    fun polynomialTermsAreStableValueSnapshots() {
        val key = MultiIndex.of(2, 0)
        val input = linkedMapOf(key to Complex.ONE)
        val p = Polynomial(2, input)
        val equivalent = Polynomial.monomial(Complex.ONE, key)
        val lookup = hashMapOf(p to 17)
        input.clear()
        input[MultiIndex.of(0, 3)] = Complex.ONE
        assertEquals(2, p.degree)
        assertTrue(p.isHomogeneous)
        assertEquals(equivalent, p)
        assertEquals(17, lookup[equivalent])
        assertEquals(Complex.ofReal(4.0), p.evaluate(listOf(Complex.ofReal(2.0), Complex.ONE)))
        assertThrows<UnsupportedOperationException> { (p.terms as MutableMap<MultiIndex, Complex>).clear() }
        val (arity, terms) = p
        assertEquals(2, arity)
        assertEquals(mapOf(key to Complex.ONE), terms)
        val copied = p.copy(terms = input)
        input.clear()
        assertEquals(3, copied.degree)
        assertEquals(equivalent, p.copy())
    }
    @Test
    fun projectiveLineRestrictionRejectsMismatchedCoordinateArity() {
        val p = Polynomial.fermat(2, 1)
        val a = HomogeneousPoint.ofDoubles(1.0, 2.0)
        val b = HomogeneousPoint.ofDoubles(3.0, 4.0)
        val wrong = HomogeneousPoint.ofDoubles(1.0, 2.0, 3.0)
        assertThrows<IllegalArgumentException> { p.restrictToProjectiveLine(wrong, b) }
        assertThrows<IllegalArgumentException> { p.restrictToProjectiveLine(a, wrong) }
        assertThrows<IllegalArgumentException> { Polynomial.fermat(3, 1).restrictToProjectiveLine(a, b) }
        assertThrows<IllegalArgumentException> { Polynomial.zero(2).restrictToProjectiveLine(a, wrong) }
        assertEquals(listOf(Complex.ofReal(3.0), Complex.ofReal(7.0)), p.restrictToProjectiveLine(a, b))
    }

    @Test
    fun scalarPruningUsesScaledCoefficientsNotScalarMagnitude() {
        val x = MultiIndex.of(1)
        val constant = MultiIndex.of(0)
        val large = Math.scalb(1.0, 60)
        val small = Math.scalb(1.0, -60)
        val p = Polynomial(1, mapOf(x to Complex(large, -large), constant to Complex.ONE))
        val realScaled = p * small
        assertEquals(setOf(x), realScaled.terms.keys)
        val real = realScaled.terms.getValue(x)
        assertEquals(1.0, real.re)
        assertEquals(-1.0, real.im)
        val imaginary = (p * Complex(0.0, small)).terms.getValue(x)
        assertEquals(1.0, imaginary.re)
        assertEquals(1.0, imaginary.im)
        assertTrue((p * 0.0).terms.isEmpty())
        assertTrue((Polynomial.monomial(Complex.ONE, x) * small).terms.isEmpty())
    }

}
