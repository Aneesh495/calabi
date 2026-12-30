package calabi.algebra

import java.math.BigInteger
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class RationalTest {

    @Test
    fun testCanonicalReduction() {
        val r1 = Rational.of(6, 8)
        assertEquals("3/4", r1.toString())

        val r2 = Rational.of(-10, -20)
        assertEquals("1/2", r2.toString())

        val r3 = Rational.of(15, -5)
        assertEquals("-3", r3.toString())
    }

    @Test
    fun testArithmeticOperations() {
        val a = Rational.of(1, 3)
        val b = Rational.of(1, 6)

        assertEquals(Rational.of(1, 2), a + b)
        assertEquals(Rational.of(1, 6), a - b)
        assertEquals(Rational.of(1, 18), a * b)
        assertEquals(Rational.of(2, 1), a / b)
    }

    @Test
    fun testHarmonicNumbers() {
        // H_1 = 1, H_2 = 3/2, H_3 = 11/6, H_4 = 25/12
        assertEquals(Rational.of(1, 1), Rational.harmonic(1))
        assertEquals(Rational.of(3, 2), Rational.harmonic(2))
        assertEquals(Rational.of(11, 6), Rational.harmonic(3))
        assertEquals(Rational.of(25, 12), Rational.harmonic(4))
    }

    @Test
    fun testBernoulliNumbers() {
        // B_0 = 1, B_1 = -1/2, B_2 = 1/6, B_3 = 0, B_4 = -1/30
        assertEquals(Rational.of(1, 1), Rational.bernoulli(0))
        assertEquals(Rational.of(-1, 2), Rational.bernoulli(1))
        assertEquals(Rational.of(1, 6), Rational.bernoulli(2))
        assertEquals(Rational.ZERO, Rational.bernoulli(3))
        assertEquals(Rational.of(-1, 30), Rational.bernoulli(4))
    }

    @Test
    fun testDivisionByZero() {
        assertThrows<IllegalArgumentException> {
            Rational.of(1, 2) / Rational.ZERO
        }
    }
    @Test
    fun testLargeBalancedRatiosConvertWithoutIntermediateInfinity() {
        val magnitude = BigInteger.TEN.pow(400)
        val num = magnitude.multiply(BigInteger.valueOf(3)).add(BigInteger.ONE)
        val den = magnitude.multiply(BigInteger.TWO)
        assertEquals(1.5, Rational.of(num, den).toDouble())
        assertEquals(-1.5, Rational.of(num.negate(), den).toDouble())
        val finiteLarge = Rational.of(magnitude.add(BigInteger.ONE), BigInteger.TEN.pow(100))
        assertEquals(1e300, finiteLarge.toDouble())
        assertEquals(Double.POSITIVE_INFINITY, Rational.of(magnitude, BigInteger.ONE).toDouble())
        assertEquals(0.0, Rational.of(BigInteger.ONE, magnitude).toDouble())
    }

    @Test
    fun testSharedDenominatorCancellationMatchesDirectProductOracle() {
        for (bits in listOf(16, 64, 256, 1024, 4096)) {
            val shared = BigInteger.ONE.shiftLeft(bits)
            for (a in listOf(3L, 5L, 7L)) for (b in listOf(11L, 13L, 17L)) {
                val d1 = shared.multiply(BigInteger.valueOf(a))
                val d2 = shared.multiply(BigInteger.valueOf(b))
                for ((n1, n2) in listOf(1L to 1L, 1L to -1L, -1L to 1L, 7L to 9L)) {
                    val left = Rational(BigInteger.valueOf(n1), d1)
                    val right = Rational(BigInteger.valueOf(n2), d2)
                    val product = d1.multiply(d2)
                    val scaledLeft = left.num.multiply(d2)
                    val scaledRight = right.num.multiply(d1)
                    val parts = left.commonDenominatorParts(right)
                    assertEquals(product.divide(shared), parts.third)
                    assertEquals(bits, product.bitLength() - parts.third.bitLength())
                    assertEquals(Rational.of(scaledLeft.add(scaledRight), product), left + right)
                    assertEquals(Rational.of(scaledLeft.subtract(scaledRight), product), left - right)
                }
            }
        }
        assertEquals(Rational.ZERO, Rational.of(17, 19) - Rational.of(17, 19))
        assertEquals(Rational.of(5, 6), Rational.of(1, 2) + Rational.of(1, 3))
    }
    @Test
    fun testMinimumExponentDoesNotRecurseOnItself() {
        assertEquals(Rational.ONE, Rational.ONE.pow(Int.MIN_VALUE))
        assertEquals(Rational.ONE, (-Rational.ONE).pow(Int.MIN_VALUE))
        assertEquals(-Rational.ONE, (-Rational.ONE).pow(Int.MIN_VALUE + 1))
        assertThrows<IllegalArgumentException> { Rational.of(2, 3).pow(Int.MIN_VALUE) }
        assertThrows<IllegalArgumentException> { Rational.ZERO.pow(Int.MIN_VALUE) }
        assertEquals(Rational.of(27, 8), Rational.of(2, 3).pow(-3))
    }
    @Test
    fun smallFieldReductionRespectsDefinedRationalArithmetic() {
        assertEquals(null, Rational.of(1, 2).smallPrimeResidue(2))
        assertEquals(1, Rational(BigInteger.TWO, BigInteger.TWO).smallPrimeResidue(2))
        assertEquals(0, Rational.ZERO.smallPrimeResidue(2))
        assertEquals(2, Rational.of(-1, 1).smallPrimeResidue(3))
        assertThrows<IllegalArgumentException> { Rational.ONE.smallPrimeResidue(4) }
        val values = (-3L..3L).flatMap { a -> (1L..4L).map { b -> Rational.of(a, b) } }
        for (prime in listOf(2, 3, 5, 7)) {
            for (a in values) for (b in values) {
                val x = a.smallPrimeResidue(prime) ?: continue
                val y = b.smallPrimeResidue(prime) ?: continue
                assertEquals((x + y) % prime, (a + b).smallPrimeResidue(prime))
                assertEquals((x * y) % prime, (a * b).smallPrimeResidue(prime))
            }
        }
        val a = Rational.of(1, 1)
        val b = Rational.of(2, 1)
        val c = Rational.of(3, 1)
        val d = Rational.of(9, 1)
        val determinant = a * d - b * c
        assertEquals(Rational.of(3, 1), determinant)
        assertEquals(0, determinant.smallPrimeResidue(3))
        assertEquals(3, determinant.smallPrimeResidue(5))
    }

    @Test
    fun rationalDoubleConversionUsesExactBinaryRounding() {
        val two53 = BigInteger.ONE.shiftLeft(53)
        val two54 = BigInteger.ONE.shiftLeft(54)
        val two1075 = BigInteger.ONE.shiftLeft(1075)
        assertEquals(Math.nextDown(1.0), Rational.of(two53.add(BigInteger.ONE), two53.add(BigInteger.TWO)).toDouble())
        assertEquals(1.0, Rational.of(two53.add(BigInteger.ONE), two53).toDouble())
        assertEquals(Math.nextUp(1.0), Rational.of(two54.add(BigInteger.valueOf(3)), two54).toDouble())
        assertEquals(0L, Rational.of(BigInteger.ONE, two1075).toDouble().toRawBits())
        assertEquals(Long.MIN_VALUE, Rational.of(BigInteger.ONE.negate(), two1075).toDouble().toRawBits())
        assertEquals(2L, Rational.of(BigInteger.valueOf(3), two1075).toDouble().toRawBits())
        val overflowTie = BigInteger.ONE.shiftLeft(1024).subtract(BigInteger.ONE.shiftLeft(970))
        assertEquals(Double.POSITIVE_INFINITY, Rational.of(overflowTie, BigInteger.ONE).toDouble())
        assertEquals(Double.MAX_VALUE, Rational.of(overflowTie.subtract(BigInteger.ONE), BigInteger.ONE).toDouble())
    }
    @Test
    fun rationalFloatConversionRoundsDirectlyAtBinary32Boundaries() {
        val one = BigInteger.ONE
        val d = one.shiftLeft(60)
        val midpoint = d.add(one.shiftLeft(36))
        assertEquals(1.0f.toRawBits(), Rational.of(midpoint, d).toFloat().toRawBits())
        assertEquals(Math.nextUp(1.0f).toRawBits(), Rational.of(midpoint.add(one), d).toFloat().toRawBits())
        assertEquals(1.0f.toRawBits(), Rational.of(midpoint.subtract(one), d).toFloat().toRawBits())
        assertEquals(Math.nextDown(-1.0f).toRawBits(), Rational.of(midpoint.add(one).negate(), d).toFloat().toRawBits())
        val underflowDen = one.shiftLeft(210)
        val underflowMid = one.shiftLeft(60)
        assertEquals(0, Rational.of(underflowMid, underflowDen).toFloat().toRawBits())
        assertEquals(1, Rational.of(underflowMid.add(one), underflowDen).toFloat().toRawBits())
        assertEquals(Int.MIN_VALUE, Rational.of(underflowMid.negate(), underflowDen).toFloat().toRawBits())
        val overflowMid = one.shiftLeft(128).subtract(one.shiftLeft(103))
        assertEquals(Float.POSITIVE_INFINITY, Rational.of(overflowMid, one).toFloat())
        assertEquals(Float.MAX_VALUE, Rational.of(overflowMid.subtract(one), one).toFloat())
    }

    @Test
    fun exactUnaryArithmeticCanonicalizesDirectRawConstruction() {
        val raw = Rational(BigInteger.valueOf(6), BigInteger.valueOf(8))
        assertEquals(Rational.of(-3, 4), -raw)
        assertEquals(Rational.of(4, 3), raw.inv())
        assertEquals(Rational.of(9, 16), raw.pow(2))
        assertEquals(Rational.of(16, 9), raw.pow(-2))
        val zero = Rational(BigInteger.ZERO, BigInteger.valueOf(9))
        assertEquals(Rational.ZERO, -zero)
        assertEquals(Rational.ZERO, zero.pow(3))
        val one = Rational(BigInteger.TWO, BigInteger.TWO)
        val negativeOne = Rational(BigInteger.TWO.negate(), BigInteger.TWO)
        assertEquals(Rational.ONE, one.pow(Int.MIN_VALUE))
        assertEquals(Rational.ONE, negativeOne.pow(Int.MIN_VALUE))
        assertEquals(-Rational.ONE, negativeOne.pow(Int.MIN_VALUE + 1))
    }
}
