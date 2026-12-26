package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class StudyChainCodecTest {
    @Test
    fun canonicalDetachedCertificateRoundTripsAndVerifies() {
        val input=StudyChainInput(StudyMatrix.integers(1,4,listOf(1,-1,0,0)),
            StudyMatrix.integers(4,1,listOf(1,1,1,0)))
        val encoded=encodeStudyInput(input)
        assertEquals(input,decodeStudyInput(encoded))
        val (exit,certificate)=studyChainCommand("certify",encoded)
        assertEquals(0,exit)
        assertTrue(certificate.startsWith("CHAIN-PROOF1\n"))
        val bundle=decodeStudyBundle(certificate)
        assertEquals(certificate,encodeStudyBundle(bundle))
        assertEquals(0 to "verified 2\n",studyChainCommand("verify",certificate))
        val invalid=bundle.proof.copy(dualCycles=bundle.proof.dualCycles.map { v->v.map { Rational.ZERO } })
        assertEquals(1 to "rejected\n",studyChainCommand("verify",encodeStudyBundle(bundle.copy(proof=invalid))))
    }

    @Test
    fun finiteCodecRejectsMalformedCanonicalDataAndContradiction() {
        assertEquals(1 to "invalid\n",studyChainCommand("certify","CHAIN1 1 1 2/2 1 1 0"))
        assertEquals(1 to "invalid\n",studyChainCommand("certify","CHAIN1 33 1"))
        assertEquals(1 to "invalid\n",studyChainCommand("certify","CHAIN1 1 1 1 1 1 0 trailing"))
        assertEquals(1 to "not-chain 0 0 1\n",studyChainCommand("certify","CHAIN1 1 1 1 1 1 1"))
        assertEquals(1 to "invalid\n",studyChainCommand("verify","CHAIN-PROOF1 0 0"))
    }
}
