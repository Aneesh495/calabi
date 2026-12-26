package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertNull
import kotlin.test.assertNotNull
import kotlin.test.assertTrue

class StudyMatrixTest {
    @Test
    fun rankMatchesEveryTwoByThreeTernaryMinorOracle() {
        for (code in 0 until 729) {
            var value = code
            val cells = List(6) { val digit = value % 3 - 1; value /= 3; digit }
            val expected = if ((0..2).any { i -> (i+1..2).any { j ->
                cells[i] * cells[3+j] != cells[j] * cells[3+i]
            } }) 2 else if (cells.any { it != 0 }) 1 else 0
            val outcome = assertNotNull(reduceStudyMatrix(StudyMatrix.integers(2,3,cells)))
            assertEquals(expected, outcome.rank, "code=$code")
            outcome.pivots.forEachIndexed { i, col ->
                assertEquals(Rational.ONE,outcome.reduced[i,col])
                for (row in 0..1) if (row != i) assertEquals(Rational.ZERO,outcome.reduced[row,col])
            }
        }
    }

    @Test
    fun rationalRowScalingSwapAndAdditionAreExact() {
        val matrix = StudyMatrix(2,3,listOf(
            listOf(Rational.ZERO, Rational.of(2,3), Rational.of(4,3)),
            listOf(Rational.of(3,2), Rational.of(1,2), Rational.of(2,1))))
        val result = assertNotNull(reduceStudyMatrix(matrix))
        assertEquals(2, result.rank)
        assertEquals(listOf(0,1), result.pivots)
        assertEquals(StudyMatrix(2,3,listOf(listOf(Rational.ONE,Rational.ZERO,Rational.of(2,3)),
                listOf(Rational.ZERO,Rational.ONE,Rational.of(2)))), result.reduced)
        assertTrue(result.steps.any { it is StudyRowStep.Swap })
        assertTrue(result.steps.any { it is StudyRowStep.Scale })
        assertTrue(result.steps.any { it is StudyRowStep.Add })
    }

    @Test
    fun exactBudgetAndZeroDimensionalSpaces() {
        val matrix=StudyMatrix.integers(2,2,listOf(0,2,1,1))
        val full=assertNotNull(reduceStudyMatrix(matrix))
        assertTrue(full.steps.isNotEmpty())
        assertNull(reduceStudyMatrix(matrix, full.steps.size-1))
        assertEquals(full, reduceStudyMatrix(matrix, full.steps.size))
        for ((r,c) in listOf(0 to 0, 0 to 4, 4 to 0)) {
            val z=StudyMatrix.zero(r,c)
            val reduced=assertNotNull(reduceStudyMatrix(z,0))
            assertEquals(0,reduced.rank)
            assertEquals(z,reduced.reduced)
        }
    }
}
