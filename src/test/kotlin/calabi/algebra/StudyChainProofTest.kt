package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertNotNull
import kotlin.test.assertTrue

class StudyChainProofTest {
    @Test
    fun allTwoByThreeTernaryCertificatesReplayIndependently() {
        for(code in 0 until 729) {
            var value=code
            val input=StudyMatrix.integers(2,3,List(6){val x=value%3-1;value/=3;x})
            val r=assertNotNull(reduceStudyMatrix(input))
            assertEquals(StudyProofStatus.VERIFIED,verifyStudyReduction(input,r))
        }
    }

    @Test
    fun exactQuotientDualCertificateAndTamperControls() {
        val out=StudyMatrix.integers(1,4,listOf(1,-1,0,0))
        val inc=StudyMatrix.integers(4,1,listOf(1,1,1,0))
        val proof=assertNotNull(certifyStudyChain(out,inc))
        assertEquals(2,proof.homology.dimension)
        assertEquals(StudyProofStatus.VERIFIED,verifyStudyChain(out,inc,proof))
        val dual=proof.dualCycles.toMutableList()
        dual[0]=List(4){Rational.ZERO}
        assertEquals(StudyProofStatus.REJECTED,verifyStudyChain(out,inc,proof.copy(dualCycles=dual)))
        val forged=proof.outbound.copy(pivots=emptyList())
        assertEquals(StudyProofStatus.REJECTED,verifyStudyChain(out,inc,proof.copy(outbound=forged)))
        val invalid=proof.span.copy(steps=proof.span.steps+StudyRowStep.Scale(0,Rational.ZERO))
        assertEquals(StudyProofStatus.REJECTED,verifyStudyChain(out,inc,proof.copy(span=invalid)))
        val used=proof.outbound.steps.size+proof.inbound.steps.size+proof.span.steps.size
        assertTrue(used>0)
        assertEquals(StudyProofStatus.BOUNDED,verifyStudyChain(out,inc,proof,used-1))
        assertEquals(StudyProofStatus.VERIFIED,verifyStudyChain(out,inc,proof,used))
    }

    @Test
    fun rankCertificateRejectsNoncanonicalEchelonAndSingularOperations() {
        val m=StudyMatrix.integers(2,2,listOf(1,2,2,4))
        val r=assertNotNull(reduceStudyMatrix(m))
        assertEquals(StudyProofStatus.REJECTED,verifyStudyReduction(m,r.copy(steps=emptyList())))
        assertEquals(StudyProofStatus.REJECTED,verifyStudyReduction(m,r.copy(steps=r.steps+StudyRowStep.Add(0,0,Rational.ONE))))
        assertEquals(StudyProofStatus.REJECTED,verifyStudyReduction(m,r.copy(pivots=listOf(1))))
        assertEquals(StudyProofStatus.VERIFIED,verifyStudyReduction(m,r))
    }
}
