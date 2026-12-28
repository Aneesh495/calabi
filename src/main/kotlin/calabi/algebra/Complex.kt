package calabi.algebra

import java.math.BigDecimal
import java.math.MathContext
import kotlin.math.*

/**
 * Complex represents an element of the field of complex numbers C.
 *
 * Implements standard field operations, complex conjugation, polar decompositions,
 * and complex analytic functions with standard branch cut conventions along the
 * negative real axis.
 *
 * All operations are pure and immutable.
 */
data class Complex(
    val re: Double,
    val im: Double
) : Comparable<Complex> {

    operator fun plus(other: Complex): Complex =
        Complex(re + other.re, im + other.im)

    operator fun plus(other: Double): Complex =
        Complex(re + other, im)

    operator fun plus(other: Number): Complex =
        this + other.toDouble()

    operator fun minus(other: Complex): Complex =
        Complex(re - other.re, im - other.im)

    operator fun minus(other: Double): Complex =
        Complex(re - other, im)

    operator fun minus(other: Number): Complex =
        this - other.toDouble()

    operator fun unaryMinus(): Complex =
        Complex(-re, -im)

    operator fun times(other: Complex): Complex {
        val ac = re * other.re
        val bd = im * other.im
        val ad = re * other.im
        val bc = im * other.re
        val real = ac - bd
        val imaginary = ad + bc
        fun fragile(a: Double, b: Double, p: Double): Boolean =
            a != 0.0 && b != 0.0 &&
                (!p.isFinite() || kotlin.math.abs(p) < java.lang.Double.MIN_NORMAL)
        // Finite operands can have individually unrepresentable products
        // whose sum/difference is representable. Preserve exact binary64
        // operands until after the addition, rounding each component once.
        if (re.isFinite() && im.isFinite() && other.re.isFinite() && other.im.isFinite() &&
            (fragile(re, other.re, ac) || fragile(im, other.im, bd) ||
             fragile(re, other.im, ad) || fragile(im, other.re, bc) ||
             !real.isFinite() || !imaginary.isFinite() ||
             (real == 0.0 && ac != 0.0 && bd != 0.0) ||
             (imaginary == 0.0 && ad != 0.0 && bc != 0.0))) {
            val a = BigDecimal(re)
            val b = BigDecimal(im)
            val c = BigDecimal(other.re)
            val d = BigDecimal(other.im)
            return Complex(a.multiply(c).subtract(b.multiply(d)).toDouble(),
                           a.multiply(d).add(b.multiply(c)).toDouble())
        }
        return Complex(real, imaginary)
    }

    operator fun times(scalar: Double): Complex =
        Complex(re * scalar, im * scalar)

    operator fun times(scalar: Number): Complex =
        this * scalar.toDouble()

    operator fun div(other: Complex): Complex {
        require(other.re != 0.0 || other.im != 0.0) { "Division by complex zero" }
        // The direct products are fast at ordinary scales. At extreme finite
        // scales their intermediate squares/products may overflow or underflow
        // even if the quotient is representable. Preserve the exact binary
        // inputs through the product and sum, rounding only the final division.
        val parts = doubleArrayOf(re, im, other.re, other.im)
        val ac = re * other.re
        val bd = im * other.im
        val bc = im * other.re
        val ad = re * other.im
        val realNumerator = ac + bd
        val imaginaryNumerator = bc - ad
        val cancelled = (realNumerator == 0.0 && ac != 0.0 && bd != 0.0) ||
            (imaginaryNumerator == 0.0 && bc != 0.0 && ad != 0.0)
        if (parts.all { it.isFinite() } && (cancelled || parts.any {
                val magnitude = kotlin.math.abs(it)
                magnitude > 1e150 || (magnitude != 0.0 && magnitude < 1e-150)
            })) {
            val a = BigDecimal(re)
            val b = BigDecimal(im)
            val c = BigDecimal(other.re)
            val d = BigDecimal(other.im)
            val denominator = c.multiply(c).add(d.multiply(d))
            return Complex(
                a.multiply(c).add(b.multiply(d)).divide(denominator, MathContext.DECIMAL128).toDouble(),
                b.multiply(c).subtract(a.multiply(d)).divide(denominator, MathContext.DECIMAL128).toDouble()
            )
        }
        val denom = other.re * other.re + other.im * other.im
        return Complex(
            realNumerator / denom,
            imaginaryNumerator / denom
        )
    }

    operator fun div(scalar: Double): Complex {
        require(scalar != 0.0) { "Division by zero scalar" }
        return Complex(re / scalar, im / scalar)
    }

    operator fun div(scalar: Number): Complex =
        this / scalar.toDouble()

    /**
     * Squared Euclidean modulus |z|^2 = re^2 + im^2.
     */
    fun normSq(): Double {
        val ordinary = re * re + im * im
        // Two individually underflowed squares can sum to a representable
        // subnormal. Retain exact represented operands in that boundary.
        if (re.isFinite() && im.isFinite() && ordinary < java.lang.Double.MIN_NORMAL &&
            (re != 0.0 || im != 0.0)) {
            val a = BigDecimal(re)
            val b = BigDecimal(im)
            return a.multiply(a).add(b.multiply(b)).toDouble()
        }
        return ordinary
    }

    /**
     * Euclidean modulus |z| = sqrt(re^2 + im^2).
     */
    fun abs(): Double = hypot(re, im)

    /**
     * Argument / phase angle in radians in the interval (-pi, pi].
     */
    fun arg(): Double = atan2(im, re)

    /**
     * Complex conjugate bar(z) = re - i * im.
     */
    fun conj(): Complex = Complex(re, -im)

    /**
     * Multiplicative inverse 1 / z.
     */
    fun inv(): Complex {
        require(re != 0.0 || im != 0.0) { "Inverse of zero complex number" }
        if (re.isFinite() && im.isFinite()) return ONE / this
        val d = normSq()
        return Complex(re / d, -im / d)
    }

    /**
     * Complex exponential exp(z) = exp(re) * (cos(im) + i * sin(im)).
     */
    fun exp(): Complex {
        val r = kotlin.math.exp(re)
        val c = kotlin.math.cos(im)
        val s = kotlin.math.sin(im)
        if ((r.isInfinite() || (r > 0.0 && r < java.lang.Double.MIN_NORMAL)) && re.isFinite() && im.isFinite()) {
            // The radial magnitude can overflow or round to a subnormal
            // before its Cartesian components are formed. Combine in log space,
            // keeping the exact signed-zero axis as a separate case.
            fun scaled(component: Double): Double =
                if (component == 0.0) component
                else Math.copySign(kotlin.math.exp(re + kotlin.math.ln(kotlin.math.abs(component))), component)
            return Complex(scaled(c), scaled(s))
        }
        return Complex(r * c, r * s)
    }

    /**
     * Principal branch of the complex logarithm ln(z) = ln|z| + i * arg(z).
     * Branch cut on the negative real axis (-infinity, 0].
     */
    fun ln(): Complex {
        val r = abs()
        require(r > 0.0) { "Logarithm of zero" }
        // Even when the components are finite, the modulus can overflow,
        // or rounding a subnormal modulus can destroy the logarithm's accuracy.
        val scale = max(kotlin.math.abs(re), kotlin.math.abs(im))
        val logRadius = if (scale.isFinite() && kotlin.math.abs(r - 1.0) <= 1e-8) {
            // Rounded hypot can equal 1 despite a nonzero exact radial
            // deviation. Form |z|^2 - 1 from represented operands first.
            val a = BigDecimal(re)
            val b = BigDecimal(im)
            val delta = a.multiply(a).add(b.multiply(b)).subtract(BigDecimal.ONE)
            if (delta.abs() < BigDecimal(java.lang.Double.MIN_NORMAL))
                delta.divide(BigDecimal(2)).toDouble()
            else 0.5 * kotlin.math.ln1p(delta.toDouble())
        } else if (scale.isFinite() && (r.isInfinite() || r < java.lang.Double.MIN_NORMAL)) {
            val ratio = min(kotlin.math.abs(re), kotlin.math.abs(im)) / scale
            kotlin.math.ln(scale) + 0.5 * kotlin.math.ln1p(ratio * ratio)
        } else kotlin.math.ln(r)
        return Complex(logRadius, arg())
    }

    /**
     * Principal square root sqrt(z) = sqrt|z| * exp(i * arg(z) / 2).
     */
    fun sqrt(): Complex {
        if (re == 0.0 && im == 0.0) return Complex(0.0, im)
        // The principal branch has well-defined infinite-axis limits.
        // Avoid evaluating infinity minus infinity in the general formula.
        if (im.isInfinite() && !re.isNaN()) return Complex(Double.POSITIVE_INFINITY, im)
        if (re == Double.POSITIVE_INFINITY && im.isFinite()) {
            return Complex(Double.POSITIVE_INFINITY, Math.copySign(0.0, im))
        }
        if (re == Double.NEGATIVE_INFINITY && im.isFinite()) {
            return Complex(0.0, Math.copySign(Double.POSITIVE_INFINITY, im))
        }
        if (re.isFinite() && im.isFinite()) {
            // Normalize before the modulus, then recover the smaller
            // component from 2uv = im rather than subtracting nearly equal terms.
            val scale = max(kotlin.math.abs(re), kotlin.math.abs(im))
            val r = hypot(re / scale, im / scale)
            val large = kotlin.math.sqrt(scale) *
                kotlin.math.sqrt((r + kotlin.math.abs(re) / scale) / 2.0)
            return if (re >= 0.0) Complex(large, im / (2.0 * large))
            else Complex(kotlin.math.abs(im) / (2.0 * large),
                Math.copySign(large, im))
        }
        val r = abs()
        val u = kotlin.math.sqrt((r + re) / 2.0)
        val v = Math.copySign(kotlin.math.sqrt(max(0.0, (r - re) / 2.0)), im)
        return Complex(u, v)
    }

    /**
     * Integer power z^n via binary exponentiation.
     */
    fun pow(n: Int): Complex {
        if (n == 0) return ONE
        // Widen before taking the magnitude: -Int.MIN_VALUE overflows Int.
        // Invert first for negative powers: an unrepresentable positive
        // power can have a representable subnormal reciprocal.
        var base = if (n < 0) this.inv() else this
        var exp = kotlin.math.abs(n.toLong())
        var result = ONE
        while (exp > 0) {
            if ((exp and 1L) == 1L) {
                result *= base
            }
            exp = exp shr 1
            if (exp > 0) base *= base
        }
        return result
    }

    /**
     * Arbitrary complex power z^w = exp(w * ln(z)).
     */
    fun pow(w: Complex): Complex {
        if (this == ZERO) {
            if (w.re > 0.0) return ZERO
            throw IllegalArgumentException("0^w is undefined for Re(w) <= 0")
        }
        return (w * this.ln()).exp()
    }

    fun pow(p: Double): Complex = pow(Complex(p, 0.0))

    // A hyperbolic factor can overflow even when a small trigonometric
    // coefficient leaves its Cartesian component finite. Keep exact axes.
    private fun hyperbolicProduct(coefficient: Double, argument: Double, odd: Boolean): Double {
        val factor = if (odd) kotlin.math.sinh(argument) else kotlin.math.cosh(argument)
        if (!factor.isInfinite() || !argument.isFinite() || !coefficient.isFinite()) {
            return coefficient * factor
        }
        val signed = if (odd) coefficient * Math.copySign(1.0, argument) else coefficient
        if (signed == 0.0) return signed
        val logMagnitude = kotlin.math.abs(argument) +
            kotlin.math.ln(kotlin.math.abs(signed)) - kotlin.math.ln(2.0)
        return Math.copySign(kotlin.math.exp(logMagnitude), signed)
    }

    fun sin(): Complex =
        Complex(hyperbolicProduct(kotlin.math.sin(re), im, false),
            hyperbolicProduct(kotlin.math.cos(re), im, true))

    fun cos(): Complex =
        Complex(hyperbolicProduct(kotlin.math.cos(re), im, false),
            hyperbolicProduct(-kotlin.math.sin(re), im, true))

    fun tan(): Complex {
        // tan(x+iy) approaches ±i as |y| grows. Dividing the overflowing
        // complex sine and cosine loses that finite result. Scale the
        // doubled-angle identity by exp(-2|y|), without doubling x.
        if (re.isFinite() && im.isFinite() && kotlin.math.abs(im) > 20.0) {
            val t = kotlin.math.exp(-2.0 * kotlin.math.abs(im))
            val sx = kotlin.math.sin(re)
            val cx = kotlin.math.cos(re)
            val denominator = 1.0 + 2.0 * (cx * cx - sx * sx) * t + t * t
            return Complex(4.0 * sx * cx * t / denominator,
                Math.copySign((1.0 - t * t) / denominator, im))
        }
        return sin() / cos()
    }

    fun sinh(): Complex =
        Complex(hyperbolicProduct(kotlin.math.cos(im), re, true),
            hyperbolicProduct(kotlin.math.sin(im), re, false))

    fun cosh(): Complex =
        Complex(hyperbolicProduct(kotlin.math.cos(im), re, false),
            hyperbolicProduct(kotlin.math.sin(im), re, true))

    /**
     * Approximate equality check with absolute and relative tolerance.
     */
    fun isCloseTo(other: Complex, tolerance: Double = 1e-12): Boolean {
        if (!re.isFinite() || !im.isFinite() || !other.re.isFinite() || !other.im.isFinite() || tolerance.isNaN()) return false
        if (tolerance == 0.0) return re == other.re && im == other.im
        // Work in a common finite scale instead of comparing squared norms
        // (both of which can overflow or underflow). Prefer subtracting first
        // when the difference is finite to retain close neighboring values.
        val scale = maxOf(1.0, kotlin.math.abs(re), kotlin.math.abs(im),
            kotlin.math.abs(other.re), kotlin.math.abs(other.im))
        fun scaledDifference(a: Double, b: Double): Double {
            val difference = a - b
            return if (difference.isFinite()) difference / scale else a / scale - b / scale
        }
        val distance = hypot(scaledDifference(re, other.re), scaledDifference(im, other.im))
        val bound = maxOf(1.0 / scale, hypot(re / scale, im / scale),
            hypot(other.re / scale, other.im / scale))
        return distance <= kotlin.math.abs(tolerance) * bound
    }

    fun isZero(tolerance: Double = 1e-14): Boolean =
        abs() <= tolerance

    fun isReal(tolerance: Double = 1e-14): Boolean =
        abs(im) <= tolerance

    override fun equals(other: Any?): Boolean {
        if (this === other) return true
        if (other !is Complex) return false
        val rA = if (re == 0.0) 0.0 else re
        val rB = if (other.re == 0.0) 0.0 else other.re
        val iA = if (im == 0.0) 0.0 else im
        val iB = if (other.im == 0.0) 0.0 else other.im
        // Match Double.compareTo and Double.hashCode for canonical NaNs as well
        // as normalized signed zeros. Raw branch-cut signs remain stored.
        return rA.toBits() == rB.toBits() && iA.toBits() == iB.toBits()
    }

    override fun hashCode(): Int {
        val r = if (re == 0.0) 0.0 else re
        val i = if (im == 0.0) 0.0 else im
        return 31 * r.hashCode() + i.hashCode()
    }

    override fun compareTo(other: Complex): Int {
        // Match the equality/hash contract for signed zero in both
        // coordinates without changing the stored branch-cut information.
        fun compareCoordinate(a: Double, b: Double): Int =
            if (a == 0.0 && b == 0.0) 0 else a.compareTo(b)
        val c = compareCoordinate(re, other.re)
        return if (c != 0) c else compareCoordinate(im, other.im)
    }

    override fun toString(): String {
        return when {
            abs(im) < 1e-15 -> String.format("%.8g", re)
            abs(re) < 1e-15 -> String.format("%.8gi", im)
            im < 0.0 -> String.format("%.8g - %.8gi", re, -im)
            else -> String.format("%.8g + %.8gi", re, im)
        }
    }

    companion object {
        val ZERO = Complex(0.0, 0.0)
        val ONE = Complex(1.0, 0.0)
        val I = Complex(0.0, 1.0)
        val PI = kotlin.math.PI
        val TWO_PI = 2.0 * kotlin.math.PI

        fun ofReal(re: Double): Complex = Complex(re, 0.0)
        fun ofImag(im: Double): Complex = Complex(0.0, im)

        fun fromPolar(r: Double, theta: Double): Complex {
            require(r >= 0.0) { "Radial distance must be non-negative" }
            return Complex(r * kotlin.math.cos(theta), r * kotlin.math.sin(theta))
        }

        fun rootsOfUnity(n: Int): List<Complex> {
            require(n >= 1) { "Root order must be at least 1" }
            return (0 until n).map { k ->
                val angle = TWO_PI * k / n
                fromPolar(1.0, angle)
            }
        }
    }
}

operator fun Double.plus(c: Complex): Complex = Complex(this + c.re, c.im)
operator fun Double.minus(c: Complex): Complex = Complex(this - c.re, -c.im)
operator fun Double.times(c: Complex): Complex = Complex(this * c.re, this * c.im)
operator fun Double.div(c: Complex): Complex = Complex(this, 0.0) / c

operator fun Number.plus(c: Complex): Complex = this.toDouble() + c
operator fun Number.minus(c: Complex): Complex = this.toDouble() - c
operator fun Number.times(c: Complex): Complex = this.toDouble() * c
operator fun Number.div(c: Complex): Complex = this.toDouble() / c
