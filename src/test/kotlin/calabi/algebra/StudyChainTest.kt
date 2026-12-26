package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.test.assertIs
import kotlin.test.assertNotNull

class StudyChainTest {
    private fun ints(r:Int,c:Int,vararg a:Int)=StudyMatrix.integers(r,c,a.toList())

    @Test
    fun finiteKernelAndQuotientRetainExplicitCycles() {
        val out=ints(1,3,1,-1,0)
        val inc=ints(3,1,1,1,0)
        val h=assertIs<StudyChainResult.Exact>(finiteChainHomology(out,inc)).value
        assertEquals(1,h.dimension)
        assertEquals(listOf(Rational.ZERO,Rational.ZERO,Rational.ONE),h.cycles.single())
        assertEquals(listOf(Rational.ONE,Rational.ONE,Rational.ZERO),h.imageBasis.single())
        for (cycle in h.cycles+h.imageBasis)
            assertEquals(listOf(Rational.ZERO),studyApply(out,cycle))
        assertEquals(1,h.outboundRank)
        assertEquals(1,h.inboundRank)
        val kernel=studyKernel(assertNotNull(reduceStudyMatrix(out)))
        assertEquals(2,kernel.size)
        assertEquals(StudyMatrix.zero(1,2),studyColumns(1,kernel.map { assertNotNull(studyApply(out,it)) }))
    }

    @Test
    fun finiteChainChecksCompositionAndReturnsNoPartialOnBound() {
        val out=ints(1,3,1,-1,0)
        val invalid=ints(3,1,1,0,0)
        assertEquals(StudyChainResult.NotChain(0,0,Rational.ONE),finiteChainHomology(out,invalid))
        val inc=ints(3,1,1,1,0)
        val h=assertIs<StudyChainResult.Exact>(finiteChainHomology(out,inc)).value
        assertTrue(h.stepsUsed>0)
        assertEquals(StudyChainResult.Bounded,finiteChainHomology(out,inc,h.stepsUsed-1))
        assertEquals(h,assertIs<StudyChainResult.Exact>(finiteChainHomology(out,inc,h.stepsUsed)).value)
        assertEquals(0,assertIs<StudyChainResult.Exact>(finiteChainHomology(StudyMatrix.zero(0,0),
            StudyMatrix.zero(0,3))).value.dimension)
    }

    @Test
    fun diagonalChainFamiliesObeyIndependentRankNullityOracle() {
        for (m in 0..8) for (r in 0..m) for (s in 0..m-r) {
            val out=StudyMatrix.integers(r,m,List(r*m) { i ->
                if (i/m==i%m) (i/m+1) else 0
            })
            val inc=StudyMatrix.integers(m,s,List(m*s) { i ->
                if (i/s==r+i%s) (i%s+2) else 0
            })
            val h=assertIs<StudyChainResult.Exact>(finiteChainHomology(out,inc)).value
            assertEquals(m-r-s,h.dimension)
            assertEquals(r,h.outboundRank)
            assertEquals(s,h.inboundRank)
            assertEquals(m-r,h.cycles.size+h.imageBasis.size)
        }
    }
}
