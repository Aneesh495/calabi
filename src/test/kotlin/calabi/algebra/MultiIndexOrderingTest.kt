package calabi.algebra

import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class MultiIndexOrderingTest {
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
}
