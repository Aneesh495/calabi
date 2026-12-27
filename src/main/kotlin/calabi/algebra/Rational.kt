package calabi.algebra

import java.math.BigDecimal
import java.math.BigInteger
import java.math.MathContext

/**
 * Rational represents an exact element of the field of rational numbers Q.
 *
 * Always maintained in canonical reduced form:
 * - denominator is strictly positive
 * - gcd(numerator, denominator) == 1
 * - zero is represented uniquely as 0/1
 */
data class Rational(
    val num: BigInteger,
    val den: BigInteger
) : Number(), Comparable<Rational> {

    init {
        require(den > BigInteger.ZERO) { "Denominator must be strictly positive" }
    }

    // Use the least common denominator, not the product, for both
    // scaled numerators. This retains exactness while avoiding duplicate
    // common factors in large intermediate integers.
    internal fun commonDenominatorParts(other: Rational): Triple<BigInteger, BigInteger, BigInteger> {
        val common = den.gcd(other.den)
        val leftScale = other.den.divide(common)
        val rightScale = den.divide(common)
        return Triple(num.multiply(leftScale), other.num.multiply(rightScale), den.multiply(leftScale))
    }

    operator fun plus(other: Rational): Rational {
        val (left, right, denominator) = commonDenominatorParts(other)
        return of(left.add(right), denominator)
    }

    operator fun plus(other: Long): Rational = this + of(other)
    operator fun plus(other: Int): Rational = this + of(other.toLong())

    operator fun minus(other: Rational): Rational {
        val (left, right, denominator) = commonDenominatorParts(other)
        return of(left.subtract(right), denominator)
    }

    operator fun minus(other: Long): Rational = this - of(other)
    operator fun minus(other: Int): Rational = this - of(other.toLong())

    operator fun unaryMinus(): Rational =
        Rational(num.negate(), den)

    operator fun times(other: Rational): Rational {
        val g1 = num.gcd(other.den)
        val g2 = den.gcd(other.num)
        val n = (num.divide(g1)).multiply(other.num.divide(g2))
        val d = (den.divide(g2)).multiply(other.den.divide(g1))
        return of(n, d)
    }

    operator fun times(other: Long): Rational = this * of(other)
    operator fun times(other: Int): Rational = this * of(other.toLong())

    operator fun div(other: Rational): Rational {
        require(other.num != BigInteger.ZERO) { "Division by rational zero" }
        return this * other.inv()
    }

    operator fun div(other: Long): Rational = this / of(other)
    operator fun div(other: Int): Rational = this / of(other.toLong())

    fun inv(): Rational {
        require(num != BigInteger.ZERO) { "Inverse of zero rational" }
        return if (num.signum() < 0) {
            Rational(den.negate(), num.negate())
        } else {
            Rational(den, num)
        }
    }

    fun abs(): Rational = if (num.signum() < 0) -this else this

    fun pow(exp: Int): Rational {
        if (exp == 0) return ONE
        // Negating Int.MIN_VALUE wraps to itself. Handle constant bases
        // exactly and reject only the unsupported nonconstant exponent.
        if (this == ONE) return ONE
        if (this == -ONE) return if (exp % 2 == 0) ONE else -ONE
        require(exp != Int.MIN_VALUE) { "Power exponent magnitude exceeds Int range" }
        if (exp < 0) return inv().pow(-exp)
        return Rational(num.pow(exp), den.pow(exp))
    }

    /**
     * Reduces this exact rational into a small finite field, if its reduced
     * denominator is invertible there. Undefined reduction is distinct
     * from the field value zero. Intended for elementary algebra studies.
     */
    fun smallPrimeResidue(prime: Int): Int? {
        require(prime in intArrayOf(2, 3, 5, 7)) { "Unsupported small prime" }
        val modulus = BigInteger.valueOf(prime.toLong())
        val canonical = of(num, den)
        val d = canonical.den.mod(modulus).toInt()
        if (d == 0) return null
        val n = canonical.num.mod(modulus).toInt()
        val reciprocal = (1 until prime).first { (d * it) % prime == 1 }
        return (n * reciprocal) % prime
    }

    fun toComplex(): Complex = Complex(toDouble(), 0.0)

    fun toBigDecimal(mc: MathContext = MathContext.DECIMAL128): BigDecimal =
        BigDecimal(num).divide(BigDecimal(den), mc)

    override fun toDouble(): Double {
        if (num.signum() == 0) return 0.0
        val magnitude = num.abs()
        val sign = num.signum()
        fun signed(x: Double): Double = if (sign < 0) -x else x

        // Find the exact floor of log2(n/d) without converting either integer.
        var exponent = magnitude.bitLength() - den.bitLength()
        if (exponent > 1024) return signed(Double.POSITIVE_INFINITY)
        if (exponent < -1075) return signed(0.0)
        val belowPower = if (exponent >= 0) magnitude < den.shiftLeft(exponent)
                         else magnitude.shiftLeft(-exponent) < den
        if (belowPower) exponent -= 1
        if (exponent > 1023) return signed(Double.POSITIVE_INFINITY)
        if (exponent < -1075) return signed(0.0)

        // Round the exact significand to nearest, ties to even. Subnormals
        // have a fixed quantum of 2^-1074, including signed rounded zero.
        val quantum = if (exponent < -1022) -1074 else exponent - 52
        val scaledNum = if (quantum < 0) magnitude.shiftLeft(-quantum) else magnitude
        val scaledDen = if (quantum > 0) den.shiftLeft(quantum) else den
        val qr = scaledNum.divideAndRemainder(scaledDen)
        val halfway = qr[1].shiftLeft(1).compareTo(scaledDen)
        val coefficient = if (halfway > 0 || (halfway == 0 && qr[0].testBit(0)))
            qr[0].add(BigInteger.ONE) else qr[0]
        return signed(Math.scalb(coefficient.toDouble(), quantum))
    }

    override fun toFloat(): Float {
        if (num.signum() == 0) return 0.0f
        val magnitude = num.abs()
        fun signed(x: Float): Float = if (num.signum() < 0) -x else x

        // Round to the binary32 quantum directly; conversion through Double
        // can erase which side of a binary32 midpoint the exact rational lies.
        var exponent = magnitude.bitLength() - den.bitLength()
        if (exponent > 128) return signed(Float.POSITIVE_INFINITY)
        if (exponent < -150) return signed(0.0f)
        val belowPower = if (exponent >= 0) magnitude < den.shiftLeft(exponent)
                         else magnitude.shiftLeft(-exponent) < den
        if (belowPower) exponent -= 1
        if (exponent > 127) return signed(Float.POSITIVE_INFINITY)
        if (exponent < -150) return signed(0.0f)
        val quantum = if (exponent < -126) -149 else exponent - 23
        val scaledNum = if (quantum < 0) magnitude.shiftLeft(-quantum) else magnitude
        val scaledDen = if (quantum > 0) den.shiftLeft(quantum) else den
        val qr = scaledNum.divideAndRemainder(scaledDen)
        val halfway = qr[1].shiftLeft(1).compareTo(scaledDen)
        val coefficient = if (halfway > 0 || (halfway == 0 && qr[0].testBit(0)))
            qr[0].add(BigInteger.ONE) else qr[0]
        // The rounded coefficient is at most 2^24, exactly representable.
        return signed(Math.scalb(coefficient.toFloat(), quantum))
    }
    override fun toLong(): Long = num.divide(den).toLong()
    override fun toInt(): Int = toLong().toInt()
    override fun toShort(): Short = toLong().toShort()
    override fun toByte(): Byte = toLong().toByte()

    override fun compareTo(other: Rational): Int =
        num.multiply(other.den).compareTo(other.num.multiply(den))

    override fun toString(): String =
        if (den == BigInteger.ONE) num.toString() else "$num/$den"

    companion object {
        val ZERO = Rational(BigInteger.ZERO, BigInteger.ONE)
        val ONE = Rational(BigInteger.ONE, BigInteger.ONE)
        val TWO = Rational(BigInteger.valueOf(2), BigInteger.ONE)
        val HALF = Rational(BigInteger.ONE, BigInteger.valueOf(2))

        fun of(numerator: BigInteger, denominator: BigInteger): Rational {
            require(denominator != BigInteger.ZERO) { "Denominator cannot be zero" }
            if (numerator == BigInteger.ZERO) return ZERO

            var n = numerator
            var d = denominator
            if (d.signum() < 0) {
                n = n.negate()
                d = d.negate()
            }
            val gcd = n.gcd(d)
            return Rational(n.divide(gcd), d.divide(gcd))
        }

        fun of(numerator: Long, denominator: Long = 1L): Rational =
            of(BigInteger.valueOf(numerator), BigInteger.valueOf(denominator))

        fun of(numerator: Int, denominator: Int = 1): Rational =
            of(BigInteger.valueOf(numerator.toLong()), BigInteger.valueOf(denominator.toLong()))

        /**
         * Binomial coefficient C(n, k).
         */
        fun binomial(n: Int, k: Int): BigInteger {
            if (k < 0 || k > n) return BigInteger.ZERO
            if (k == 0 || k == n) return BigInteger.ONE
            val m = if (k > n - k) n - k else k
            var result = BigInteger.ONE
            for (i in 1..m) {
                result = result.multiply(BigInteger.valueOf((n - i + 1).toLong()))
                    .divide(BigInteger.valueOf(i.toLong()))
            }
            return result
        }

        /**
         * Harmonic number H_n = sum_{k=1}^n 1/k.
         */
        fun harmonic(n: Int): Rational {
            require(n >= 0) { "n must be non-negative" }
            var sum = ZERO
            for (k in 1..n) {
                sum += of(1, k)
            }
            return sum
        }

        /**
         * First Bernoulli numbers B_n (with B_1 = -1/2) via the exact recursive definition:
         * B_m = -1/(m+1) * sum_{k=0}^{m-1} binom(m+1, k) * B_k
         */
        fun bernoulli(n: Int): Rational {
            require(n >= 0) { "Index must be non-negative" }
            val b = Array(n + 1) { ZERO }
            b[0] = ONE
            for (m in 1..n) {
                var sum = ZERO
                for (k in 0 until m) {
                    val c = binomial(m + 1, k)
                    sum += b[k] * of(c, BigInteger.ONE)
                }
                b[m] = -sum / (m + 1)
            }
            return b[n]
        }
    }
}
