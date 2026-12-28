package calabi.algebra

import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import kotlin.math.PI
import kotlin.math.sqrt
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class ComplexTest {

    @Test
    fun testBasicArithmetic() {
        val a = Complex(3.0, 4.0)
        val b = Complex(1.0, -2.0)

        val sum = a + b
        assertEquals(4.0, sum.re, 1e-12)
        assertEquals(2.0, sum.im, 1e-12)

        val diff = a - b
        assertEquals(2.0, diff.re, 1e-12)
        assertEquals(6.0, diff.im, 1e-12)

        val prod = a * b
        // (3+4i)(1-2i) = 3 - 6i + 4i - 8i^2 = 11 - 2i
        assertEquals(11.0, prod.re, 1e-12)
        assertEquals(-2.0, prod.im, 1e-12)

        val div = a / b
        // (3+4i)/(1-2i) = (3+4i)(1+2i)/5 = (3 + 6i + 4i - 8)/5 = -1 + 2i
        assertEquals(-1.0, div.re, 1e-12)
        assertEquals(2.0, div.im, 1e-12)
    }

    @Test
    fun testModulusAndConjugate() {
        val z = Complex(3.0, 4.0)
        assertEquals(5.0, z.abs(), 1e-12)
        assertEquals(25.0, z.normSq(), 1e-12)
        assertEquals(Complex(3.0, -4.0), z.conj())

        // z * conj(z) = |z|^2
        val prod = z * z.conj()
        assertEquals(25.0, prod.re, 1e-12)
        assertEquals(0.0, prod.im, 1e-12)
    }

    @Test
    fun testEulerIdentity() {
        // e^(i * pi) + 1 = 0
        val eIpi = (Complex.I * PI).exp()
        val result = eIpi + Complex.ONE
        assertTrue(result.abs() < 1e-12, "Euler identity error: $result")
    }

    @Test
    fun testPowersAndRoots() {
        val z = Complex(1.0, 1.0)
        val z8 = z.pow(8)
        // (1+i)^2 = 2i, (1+i)^4 = -4, (1+i)^8 = 16
        assertEquals(16.0, z8.re, 1e-12)
        assertEquals(0.0, z8.im, 1e-12)

        val w = Complex(0.0, 4.0)
        val sqrtW = w.sqrt()
        // sqrt(4i) = sqrt(2) + sqrt(2)i
        val expected = sqrt(2.0)
        assertEquals(expected, sqrtW.re, 1e-12)
        assertEquals(expected, sqrtW.im, 1e-12)
    }

    @Test
    fun testMinimumIntegerExponentUsesFullMagnitude() {
        for (base in listOf(Complex.ONE, -Complex.ONE, Complex.I, -Complex.I)) {
            assertEquals(Complex.ONE, base.pow(Int.MIN_VALUE))
        }
        assertEquals(-Complex.I, Complex.I.pow(Int.MAX_VALUE))
        assertEquals(Complex.I, Complex.I.pow(-3))
        assertEquals(Complex.ONE, Complex.ZERO.pow(0))
        assertThrows<IllegalArgumentException> { Complex.ZERO.pow(-1) }
    }

    @Test
    fun testRootsOfUnity() {
        val roots5 = Complex.rootsOfUnity(5)
        assertEquals(5, roots5.size)
        // All have norm 1 and 5th power is 1
        for (r in roots5) {
            assertEquals(1.0, r.abs(), 1e-12)
            val r5 = r.pow(5)
            assertTrue(r5.isCloseTo(Complex.ONE, 1e-10))
        }
    }

    @Test
    fun testDivisionAndInverseAcrossRepresentableScales() {
        for (scale in listOf(1e-200, 1e200)) {
            val z = Complex(3.0 * scale, 4.0 * scale)
            val w = Complex(scale, -2.0 * scale)
            val quotient = z / w
            assertEquals(-1.0, quotient.re, 1e-12)
            assertEquals(2.0, quotient.im, 1e-12)
            val reciprocal = Complex(scale, scale).inv()
            assertEquals(0.5, reciprocal.re * scale, 1e-12)
            assertEquals(-0.5, reciprocal.im * scale, 1e-12)
        }
        val same = Complex(Double.MAX_VALUE, Double.MAX_VALUE)
        assertEquals(Complex.ONE, same / same)
    }

    @Test
    fun testClosenessDoesNotCompareOverflowedOrUnderflowedSquares() {
        assertTrue(!Complex(1e308, 0.0).isCloseTo(Complex(-1e308, 0.0)))
        assertTrue(!Complex(1e-200, 0.0).isCloseTo(Complex.ZERO, 0.0))
        assertTrue(!Complex(1e308, 1e-200).isCloseTo(Complex(1e308, 0.0), 0.0))
        assertTrue(Complex(1e308, 1e308).isCloseTo(Complex(1e308 * (1.0 - 1e-13), 1e308)))
        assertTrue(Complex(1e-200, 0.0).isCloseTo(Complex.ZERO, 1e-12))
        assertTrue(!Complex(Double.POSITIVE_INFINITY, 0.0).isCloseTo(Complex.ONE))
    }

    @Test
    fun testPrincipalRootRetainsSmallComponentsAndFiniteExtremes() {
        val nearReal = Complex(1.0, 1e-20).sqrt()
        assertEquals(1.0, nearReal.re, 1e-15)
        assertEquals(1.0, nearReal.im / 5e-21, 1e-15)
        val belowCut = Complex(-1.0, -1e-20).sqrt()
        assertEquals(1.0, belowCut.re / 5e-21, 1e-15)
        assertEquals(-1.0, belowCut.im, 1e-15)
        val large = Complex(Double.MAX_VALUE, Double.MAX_VALUE).sqrt()
        assertTrue(large.re.isFinite() && large.im.isFinite())
        assertEquals(1.0, (large.im / Double.MAX_VALUE) * (2.0 * large.re), 1e-14)
        val tiny = Complex(Double.MIN_VALUE, 0.0).sqrt()
        assertEquals(sqrt(Double.MIN_VALUE), tiny.re)
        assertEquals(0.0, tiny.im)
    }

    @Test
    fun testPrincipalLogAtFiniteMagnitudeExtremes() {
        for (scale in listOf(Double.MIN_VALUE, Double.MAX_VALUE)) {
            for (realSign in listOf(-1.0, 1.0)) {
                for (imagSign in listOf(-1.0, 1.0)) {
                    val z = Complex(realSign * scale, imagSign * scale)
                    val result = z.ln()
                    // Equal magnitudes give |z| = sqrt(2) * scale exactly.
                    assertEquals(kotlin.math.ln(scale) + kotlin.math.ln(2.0) / 2.0,
                        result.re, 2e-13)
                    val angle = if (realSign > 0.0) PI / 4.0 else 3.0 * PI / 4.0
                    assertEquals(imagSign * angle, result.im, 1e-15)
                }
            }
        }
        assertEquals(kotlin.math.ln(5.0), Complex(3.0, 4.0).ln().re, 1e-15)
        assertThrows<IllegalArgumentException> { Complex.ZERO.ln() }
    }

    @Test
    fun testSignedZeroOrderingMatchesFiniteComplexEquality() {
        val coordinates = listOf(-1.0, -0.0, 0.0, Double.MIN_VALUE, 1.0)
        val values = coordinates.flatMap { a -> coordinates.map { b -> Complex(a, b) } }
        for (a in values) for (b in values) {
            assertEquals(a == b, a.compareTo(b) == 0)
            assertEquals(a.compareTo(b).compareTo(0), -b.compareTo(a).compareTo(0))
        }
        assertEquals(values.toSet().size, java.util.TreeSet(values).size)
        // The precise sign is still stored for functions with branch cuts.
        assertEquals((-0.0).toRawBits(), Complex(-0.0, -0.0).im.toRawBits())
    }

    @Test
    fun negativeIntegerPowersKeepRepresentableReciprocals() {
        // Exact powers of two are independent closed-form binary controls.
        for (exponent in listOf(510, 512, 520, 530, 537)) {
            val base = Math.scalb(1.0, exponent)
            val expected = Math.scalb(1.0, -2 * exponent)
            val value = Complex(base, 0.0).pow(-2)
            assertEquals(expected, value.re)
            assertTrue(value.im == 0.0)
            val imaginary = Complex(0.0, base).pow(-2)
            assertEquals(-expected, imaginary.re)
            assertTrue(imaginary.im == 0.0)
        }
        assertEquals(Complex(0.25, 0.0), Complex(2.0, 0.0).pow(-2))
        assertEquals(Complex(-1.0, 0.0), Complex.I.pow(-2))
        assertThrows<IllegalArgumentException> { Complex.ZERO.pow(-1) }
    }

    @Test
    fun principalSquareRootPreservesSignedZeroBranchSide() {
        for (value in listOf(0.0, 1.0, 4.0, Double.MIN_VALUE, Double.MAX_VALUE)) {
            val above = Complex(-value, 0.0).sqrt()
            val below = Complex(-value, -0.0).sqrt()
            assertEquals(Math.sqrt(value), above.im)
            assertEquals((-above.im).toRawBits(), below.im.toRawBits())
            assertEquals(0.0.toRawBits(), above.re.toRawBits())
            assertEquals(0.0.toRawBits(), below.re.toRawBits())
        }
        assertEquals((-0.0).toRawBits(), Complex(4.0, -0.0).sqrt().im.toRawBits())
        assertEquals((-0.0).toRawBits(), Complex(0.0, -0.0).sqrt().im.toRawBits())
        assertEquals(0.0.toRawBits(), Complex(-0.0, -0.0).sqrt().re.toRawBits())
    }

    @Test
    fun testDivisionByZeroThrows() {
        val a = Complex(1.0, 2.0)
        assertThrows<IllegalArgumentException> {
            a / Complex.ZERO
        }
    }
    @Test
    fun multiplicationRoundsFiniteExtremeProductsOnlyAfterAddition() {
        val max=Double.MAX_VALUE
        val huge=Complex(max,max)*Complex(2.0,2.0)
        assertEquals(0.0,huge.re)
        assertEquals(Double.POSITIVE_INFINITY,huge.im)
        val pure=Complex(max,max)*Complex(2.0,-2.0)
        assertEquals(Double.POSITIVE_INFINITY,pure.re)
        assertEquals(0.0,pure.im)
        val tiny=1.2e-162
        val sub=Complex(tiny,tiny)*Complex(tiny,-tiny)
        assertEquals(Double.MIN_VALUE,sub.re)
        assertEquals(0.0,sub.im)
        val neg=Complex(-tiny,-tiny)*Complex(tiny,-tiny)
        assertEquals(-Double.MIN_VALUE,neg.re)
        assertEquals(0.0,neg.im)
        assertEquals(Complex(-5.0,10.0), Complex(1.0,2.0)*Complex(3.0,4.0))
    }

    @Test
    fun complexExpRetainsRepresentableComponentsWhenMagnitudeOverflows() {
        for (phase in listOf(0.0,-0.0)) {
            val z=Complex(1000.0,phase).exp()
            assertEquals(Double.POSITIVE_INFINITY,z.re)
            assertEquals(phase.toRawBits(),z.im.toRawBits())
        }
        for (phase in listOf(1e-3,-1e-3,1e-200,-1e-200)) {
            val z=Complex(710.0,phase).exp()
            val expected=kotlin.math.exp(700.0)*(kotlin.math.exp(10.0)*kotlin.math.sin(phase))
            assertTrue(z.im.isFinite())
            assertEquals(1.0,z.im/expected,1e-12)
        }
        val nearImaginary=Complex(710.0,PI/2.0).exp()
        val expected=kotlin.math.exp(700.0)*(kotlin.math.exp(10.0)*kotlin.math.cos(PI/2.0))
        assertTrue(nearImaginary.re.isFinite())
        assertEquals(1.0,nearImaginary.re/expected,1e-12)
        assertEquals(Double.POSITIVE_INFINITY,nearImaginary.im)
        val ordinary=Complex(1.0,0.5).exp()
        assertEquals(kotlin.math.exp(1.0)*kotlin.math.cos(0.5),ordinary.re)
    }
    @Test
    fun complexTangentRetainsFiniteLimitsBeyondHyperbolicOverflow() {
        for (x in listOf(0.0, 0.25, -1.0, Double.MAX_VALUE)) {
            val upper = Complex(x, 1000.0).tan()
            val lower = Complex(x, -1000.0).tan()
            assertEquals(0.0, kotlin.math.abs(upper.re))
            assertEquals(1.0, upper.im)
            assertEquals(0.0, kotlin.math.abs(lower.re))
            assertEquals(-1.0, lower.im)
        }
        val moderate=Complex(0.25,30.0).tan()
        val expected=kotlin.math.sin(0.5)/kotlin.math.cosh(60.0)
        assertEquals(1.0,moderate.re/expected,1e-12)
        assertEquals(1.0,moderate.im,1e-14)
        assertEquals(kotlin.math.tan(0.25),Complex(0.25,0.0).tan().re,1e-12)
    }

    @Test
    fun complexTrigonometricProductsKeepFiniteCartesianComponents() {
        for (sign in listOf(1.0, -1.0)) {
            val y = sign * 1000.0
            val tiny = 1e-200
            val expected = kotlin.math.exp(700.0) * (kotlin.math.exp(300.0) * tiny / 2.0)
            val sine = Complex(tiny, y).sin()
            val cosine = Complex(tiny, y).cos()
            assertTrue(sine.re.isFinite())
            assertEquals(1.0, sine.re / expected, 1e-12)
            assertEquals(-sign, cosine.im / expected, 1e-12)
            assertEquals(0.0, Complex(0.0, y).sin().re)
            assertTrue(Complex(0.0, y).cos().im == 0.0)
            val hyperSine = Complex(y, tiny).sinh()
            val hyperCosine = Complex(y, tiny).cosh()
            assertEquals(1.0, hyperSine.im / expected, 1e-12)
            assertEquals(sign, hyperCosine.im / expected, 1e-12)
            assertTrue(Complex(y, 0.0).sinh().im == 0.0)
        }
        assertEquals(kotlin.math.sin(0.5), Complex(0.5, 0.0).sin().re)
    }

    @Test
    fun squaredNormRoundsAggregateSubnormalOnlyOnce() {
        val tiny = 1.2e-162
        assertEquals(0.0, tiny * tiny)
        assertEquals(Double.MIN_VALUE, Complex(tiny, tiny).normSq())
        assertEquals(Double.MIN_VALUE, Complex(-tiny, tiny).normSq())
        assertEquals(0.0, Complex(tiny, 0.0).normSq())
        assertEquals(25.0, Complex(3.0, 4.0).normSq())
        assertEquals(Double.POSITIVE_INFINITY, Complex(Double.MAX_VALUE, Double.MAX_VALUE).normSq())
    }
    @Test
    fun complexEqualityAndOrderingAgreeForAllSpecialCoordinates() {
        val values = listOf(-Double.POSITIVE_INFINITY, -1.0, -0.0, 0.0, 1.0,
            Double.POSITIVE_INFINITY, Double.NaN, Double.fromBits(0x7ff8000000000001L))
        for (a in values) for (b in values) for (c in values) for (d in values) {
            val left = Complex(a, b)
            val right = Complex(c, d)
            assertEquals(left.compareTo(right) == 0, left == right)
            if (left == right) assertEquals(left.hashCode(), right.hashCode())
        }
        val left = Complex(Double.NaN, -0.0)
        val right = Complex(Double.fromBits(0x7ff8000000000001L), 0.0)
        assertEquals(1, hashSetOf(left, right).size)
        assertEquals(1, sortedSetOf(left, right).size)
        assertEquals((-0.0).toRawBits(), left.im.toRawBits())
    }
    @Test
    fun normalProductsRetainExactCancellationResidual() {
        val e = Math.scalb(1.0, -27)
        val a = Complex(1.0 + e, 1.0)
        val b = Complex(1.0 - e, 1.0)
        assertEquals(1.0, (1.0 + e) * (1.0 - e))
        assertEquals(-e * e, (a * b).re)
        assertEquals(-e * e, (b * a).re)
        assertEquals(-e * e, (a * Complex(-1.0, 1.0 - e)).im)
        assertEquals(2.0, (a * b).im)
        assertEquals(0.0, (Complex(1.0, 1.0) * Complex(1.0, 1.0)).re)
    }

    @Test
    fun divisionRetainsNormalProductCancellationResidual() {
        val e = Math.scalb(1.0, -27)
        val c = 1.0 - e
        val denominator = c * c + 1.0
        val expected = -e * e / denominator
        assertEquals(0.0, (1.0 + e) * c - 1.0)
        val real = Complex(1.0 + e, 1.0) / Complex(c, -1.0)
        val imaginary = Complex(1.0, 1.0 + e) / Complex(c, 1.0)
        assertEquals(1.0, real.re / expected, 1e-15)
        assertEquals(1.0, imaginary.im / expected, 1e-15)
        assertEquals(0.0, (Complex(1.0, 1.0) / Complex(1.0, 1.0)).im)
    }

    @Test
    fun principalSquareRootRetainsInfiniteAxisLimitsAndSigns() {
        for (side in listOf(-3.0, -0.0, 0.0, 3.0)) {
            val positive = Complex(Double.POSITIVE_INFINITY, side).sqrt()
            assertEquals(Double.POSITIVE_INFINITY, positive.re)
            assertEquals(Math.copySign(0.0, side).toRawBits(), positive.im.toRawBits())
            val negative = Complex(Double.NEGATIVE_INFINITY, side).sqrt()
            assertEquals(0.0.toRawBits(), negative.re.toRawBits())
            assertEquals(Math.copySign(Double.POSITIVE_INFINITY, side), negative.im)
        }
        for (re in listOf(-Double.POSITIVE_INFINITY, -1.0, 0.0, 1.0, Double.POSITIVE_INFINITY)) {
            for (im in listOf(Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY)) {
                val root = Complex(re, im).sqrt()
                assertEquals(Double.POSITIVE_INFINITY, root.re)
                assertEquals(im, root.im)
            }
        }
        assertEquals(Complex(2.0, 1.0), Complex(3.0, 4.0).sqrt())
    }

    @Test
    fun complexExpDoesNotRoundSubnormalRadiusBeforeCartesianComponents() {
        // exp(-745) / MIN_VALUE is approximately 0.571, while
        // cos(0.6) and sin(0.6) scale this below the half-unit threshold.
        for (phase in listOf(0.6, -0.6)) {
            val z = Complex(-745.0, phase).exp()
            assertEquals(0.0.toRawBits(), z.re.toRawBits())
            assertEquals(Math.copySign(0.0,phase).toRawBits(), z.im.toRawBits())
        }
        val axis = Complex(-745.0, -0.0).exp()
        assertEquals(Double.MIN_VALUE, axis.re)
        assertEquals((-0.0).toRawBits(), axis.im.toRawBits())
        val control = Complex(-744.0, 0.6).exp()
        assertEquals(Double.MIN_VALUE, control.re)
        assertEquals(Double.MIN_VALUE, control.im)
    }

    // Native matrix integration controls live in this existing, explicitly executed
    // Kotlin suite so factorization regressions cannot be silently omitted.
    @Test
    fun choleskyRejectsNonHermitianAndNonfiniteMatrices() {
        val nonHermitian = calabi.linalg.ComplexMatrix.identity(2)
        nonHermitian.set(0, 1, Complex(3.0, 2.0))
        assertThrows<IllegalArgumentException> { calabi.linalg.Cholesky.factorize(nonHermitian) }
        val imaginaryDiagonal = calabi.linalg.ComplexMatrix.identity(2)
        imaginaryDiagonal.set(0, 0, Complex(1.0, 1.0))
        assertThrows<IllegalArgumentException> { calabi.linalg.Cholesky.factorize(imaginaryDiagonal) }
        val invalid = calabi.linalg.ComplexMatrix.identity(2)
        invalid.set(0, 1, Complex(Double.NaN, 0.0))
        assertTrue(!invalid.isHermitian())
        assertThrows<IllegalArgumentException> { calabi.linalg.Cholesky.factorize(invalid) }
        val infinite = calabi.linalg.ComplexMatrix.identity(2)
        infinite.set(1, 1, Complex(Double.POSITIVE_INFINITY, 0.0))
        assertTrue(!infinite.isHermitian())
        assertThrows<IllegalArgumentException> { calabi.linalg.Cholesky.factorize(infinite) }
    }

    @Test
    fun qrAndCholeskyPreserveFiniteWellConditionedScaleExtremes() {
        for (scale in listOf(1e-200, 1e200)) {
            val input = calabi.linalg.ComplexMatrix(3, 2)
            input.set(0, 0, Complex(scale, scale))
            input.set(1, 1, Complex(scale, -scale))
            val qr = calabi.linalg.QRFactorization.factorize(input)
            val restored = qr.q * qr.r
            for (i in 0..2) for (j in 0..1) {
                assertEquals(input.getRe(i,j)/scale, restored.getRe(i,j)/scale, 1e-12)
                assertEquals(input.getIm(i,j)/scale, restored.getIm(i,j)/scale, 1e-12)
            }
            val identity = qr.q.conjugateTranspose() * qr.q
            for (i in 0..1) for (j in 0..1)
                assertEquals(if (i==j) 1.0 else 0.0, identity.getRe(i,j), 1e-12)
            val diagonal = calabi.linalg.ComplexMatrix.identity(2) * scale
            val l = calabi.linalg.Cholesky.factorize(diagonal).lMatrix
            val reconstructed = l * l.conjugateTranspose()
            assertEquals(1.0, reconstructed.getRe(0,0)/scale, 1e-12)
            assertEquals(1.0, reconstructed.getRe(1,1)/scale, 1e-12)
        }
        val dependent = calabi.linalg.ComplexMatrix(2, 2)
        dependent.set(0,0,Complex.ONE)
        dependent.set(0,1,Complex.ONE)
        assertThrows<IllegalArgumentException> { calabi.linalg.QRFactorization.factorize(dependent) }
    }
    @Test
    fun hermitianProjectionMatchesExactMidpointAtFloatingPointBoundaries() {
        val boundary = listOf(Double.MAX_VALUE, Math.nextDown(Double.MAX_VALUE),
            Double.MAX_VALUE / 2.0, Math.nextUp(Double.MAX_VALUE / 2.0),
            1.0, Math.nextUp(1.0), java.lang.Double.MIN_NORMAL,
            Math.nextDown(java.lang.Double.MIN_NORMAL), Double.MIN_VALUE * 3,
            Double.MIN_VALUE * 2, Double.MIN_VALUE, 0.0)
        val values = boundary + boundary.map { -it }
        val exact = { a: Double, b: Double -> java.math.BigDecimal(a)
            .add(java.math.BigDecimal(b)).divide(java.math.BigDecimal(2)).toDouble() }
        fun check(a: Double, b: Double) {
            val input = calabi.linalg.ComplexMatrix(2, 2)
            input.set(0, 0, 1.0, 3.0)
            input.set(1, 1, 2.0, -5.0)
            input.set(0, 1, a, a)
            input.set(1, 0, b, -b)
            val result = input.hermitianPart()
            val expected = exact(a,b)
            assertTrue(result.getRe(0,1) == expected,
                "real midpoint for $a and $b: ${result.getRe(0,1)} != $expected")
            assertTrue(result.getIm(0,1) == expected,
                "imaginary midpoint for $a and $b")
            assertTrue(result.getRe(1,0) == expected && result.getIm(1,0) == -expected)
            assertTrue(result.isHermitian(0.0))
            assertEquals(0.0, result.getIm(0,0))
            assertEquals(0.0, result.getIm(1,1))
        }
        for (a in values) for (b in values) check(a,b)
        val random = java.util.Random(6035L)
        repeat(4096) {
            val a = Double.fromBits(random.nextLong())
            val b = Double.fromBits(random.nextLong())
            if (a.isFinite() && b.isFinite()) check(a,b)
        }
    }

    @Test
    fun complexLogRetainsSmallRadialDeviationFromUnitCircle() {
        for (y in listOf(1e-10, 1e-100, 1e-150)) {
            val expected = 0.5 * Math.log1p(y * y)
            for (z in listOf(Complex(1.0,y),Complex(-1.0,y),Complex(y,1.0),Complex(y,-1.0))) {
                val actual = z.ln()
                assertTrue(actual.re > 0.0, "lost nonzero radial log for $z")
                assertTrue(kotlin.math.abs(actual.re / expected - 1.0) < 1e-14)
                assertEquals(z.arg(),actual.im,0.0)
            }
        }
    }
}
