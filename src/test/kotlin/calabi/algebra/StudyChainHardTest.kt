package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertNotNull
import kotlin.test.assertTrue

class StudyChainHardTest {
    @Test
    fun rationalBasisChangePreservesEightDimensionalQuotientAndDualCertificate() {
        val n=24
        val p=MutableList(n){i->MutableList(n){j->if(i==j) Rational.ONE else Rational.ZERO}}
        val inverse=MutableList(n){i->MutableList(n){j->if(i==j) Rational.ONE else Rational.ZERO}}
        // Analytically invertible elementary basis change, built independently
        // of the reducer and checker with explicit inverse column updates.
        for(k in 0 until 96) {
            val a=(k*7+1)%n
            var b=(k*11+5)%n
            if(a==b)b=(b+1)%n
            val factor=Rational.of(if(k%2==0)1 else -1,1+k%3)
            for(j in 0 until n)p[a][j]=p[a][j]+factor*p[b][j]
            for(i in 0 until n)inverse[i][b]=inverse[i][b]-factor*inverse[i][a]
        }
        for(i in 0 until n) for(j in 0 until n) {
            val dot=(0 until n).fold(Rational.ZERO){acc,k->acc+p[i][k]*inverse[k][j]}
            assertEquals(if(i==j)Rational.ONE else Rational.ZERO,dot)
        }
        val out=StudyMatrix(8,n,inverse.take(8).map { it.toList() })
        val inc=StudyMatrix(n,8,p.map { it.subList(8,16).toList() })
        for(i in 0 until 8)for(j in 0 until 8) {
            val dot=(0 until n).fold(Rational.ZERO){acc,k->acc+out[i,k]*inc[k,j]}
            assertEquals(Rational.ZERO,dot)
        }
        val proof=assertNotNull(certifyStudyChain(out,inc))
        assertEquals(8,proof.homology.outboundRank)
        assertEquals(8,proof.homology.inboundRank)
        assertEquals(8,proof.homology.dimension)
        assertEquals(593,proof.homology.stepsUsed)
        val verificationSteps=proof.outbound.steps.size+proof.inbound.steps.size+proof.span.steps.size
        assertEquals(76,verificationSteps)
        assertEquals(StudyProofStatus.VERIFIED,verifyStudyChain(out,inc,proof,verificationSteps))
        assertEquals(StudyProofStatus.BOUNDED,verifyStudyChain(out,inc,proof,verificationSteps-1))
        val encoded=encodeStudyBundle(StudyChainBundle(StudyChainInput(out,inc),proof))
        assertEquals(0 to "verified 8\n",studyChainCommand("verify",encoded))
        assertEquals(encoded,encodeStudyBundle(decodeStudyBundle(encoded)))
        assertTrue(encoded.length>1000)
        println("FINITE-CHAIN-HARD dimension=24 ranks=8,8 quotient=8 producerSteps=593 verifierSteps=76 certificateChars=${encoded.length}")
    }
}
