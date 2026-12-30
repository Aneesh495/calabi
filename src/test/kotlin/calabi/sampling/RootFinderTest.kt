package calabi.sampling

import calabi.algebra.Complex
import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class RootFinderTest {

    @Test
    fun testKnownRootsQuartic() {
        // (t - 1)(t + 2)(t - 3i)(t + 3i) = t^4 + t^3 + 7t^2 + 9t - 18
        val coeffs = listOf(
            Complex.ofReal(-18.0),
            Complex.ofReal(9.0),
            Complex.ofReal(7.0),
            Complex.ofReal(1.0),
            Complex.ofReal(1.0)
        )

        val roots = DurandKernerRoots.findRoots(coeffs)
        assertEquals(4, roots.size)

        val expectedRoots = listOf(
            Complex.ofReal(1.0),
            Complex.ofReal(-2.0),
            Complex(0.0, 3.0),
            Complex(0.0, -3.0)
        )

        for (expected in expectedRoots) {
            val matched = roots.any { it.isCloseTo(expected, 1e-8) }
            assertTrue(matched, "Expected root $expected not found in computed roots: $roots")
        }
    }

    @Test
    fun testRootsOfUnityFifthDegree() {
        // t^5 - 1 = 0 => coeffs = [-1, 0, 0, 0, 0, 1]
        val coeffs = listOf(
            Complex.ofReal(-1.0),
            Complex.ZERO,
            Complex.ZERO,
            Complex.ZERO,
            Complex.ZERO,
            Complex.ONE
        )

        val roots = DurandKernerRoots.findRoots(coeffs)
        assertEquals(5, roots.size)

        for (r in roots) {
            assertEquals(1.0, r.abs(), 1e-10)
            val r5 = r.pow(5)
            assertTrue(r5.isCloseTo(Complex.ONE, 1e-10))
        }
    }
    @Test
    fun testSeparatedQuadraticRootsRetainSmallRoot() {
        // Independent root construction, rather than reconstructing the
        // smaller root with the same subtraction as the solver.
        for (scale in listOf(1e6, 1e8, 1e10, 1e12, 1e14)) {
            for (phase in listOf(Complex.ONE, Complex(-1.0, 0.0), Complex(0.6, 0.8), Complex(-0.8, 0.6))) {
                val large = phase * scale
                val small = Complex(0.75, -0.25) / scale
                val coefficients = listOf(large * small, -(large + small), Complex.ONE)
                val roots = DurandKernerRoots.findRoots(coefficients).sortedBy { it.abs() }
                assertEquals(2, roots.size)
                assertTrue((roots[0] - small).abs() <= 1e-12 * small.abs(),
                    "small root at scale $scale, phase $phase: $roots")
                assertTrue((roots[1] - large).abs() <= 1e-12 * large.abs(),
                    "large root at scale $scale, phase $phase: $roots")
            }
        }
        // Preserve the double zero and the exact zero companion.
        assertTrue(DurandKernerRoots.findRoots(listOf(Complex.ZERO, Complex.ZERO, Complex.ONE))
            .all { it.abs() == 0.0 })
        val zeros = DurandKernerRoots.findRoots(listOf(Complex.ZERO, Complex.ofReal(-3.0), Complex.ONE))
        assertTrue(zeros.any { it.abs() == 0.0 })
        assertTrue(zeros.any { it.isCloseTo(Complex.ofReal(3.0), 1e-12) })
    }

    @Test
    fun testExtremeQuadraticRootsRemainFiniteAtRepresentableScales() {
        // Prescribe roots independently at opposite magnitudes. b^2 can
        // overflow although each root and every input coefficient is finite.
        for (scale in listOf(1e160, 1e200, 1e300)) {
            for (phase in listOf(Complex.ONE, Complex(-1.0, 0.0), Complex(0.6, 0.8), Complex(-0.8, 0.6))) {
                val large = phase * scale
                val small = Complex(0.75, -0.25) / scale
                val coefficients = listOf(large * small, -(large + small), Complex.ONE)
                val roots = DurandKernerRoots.findRoots(coefficients).sortedBy { it.abs() }
                assertEquals(2, roots.size)
                assertTrue(roots.all { it.re.isFinite() && it.im.isFinite() }, "nonfinite roots at $scale: $roots")
                assertTrue((roots[0] - small).abs() <= 2e-12 * small.abs(), "small root at $scale: $roots")
                assertTrue((roots[1] - large).abs() <= 2e-12 * large.abs(), "large root at $scale: $roots")
            }
        }
        // Exactly representable tiny squares, including subnormal coefficients.
        for (exp in listOf(-500, -520, -535)) {
            val scale = Math.scalb(1.0, exp)
            val square = Math.scalb(1.0, 2 * exp)
            val roots = DurandKernerRoots.findRoots(listOf(Complex.ofReal(-square), Complex.ZERO, Complex.ONE))
            assertTrue(roots.any { (it - Complex.ofReal(scale)).abs() <= 1e-12 * scale })
            assertTrue(roots.any { (it + Complex.ofReal(scale)).abs() <= 1e-12 * scale })
        }
    }

    @Test
    fun testNonzeroPolynomialScalingDoesNotChangeRoots() {
        // The input is homogeneous in its coefficients. A tiny nonzero
        // leading coefficient is not a degree reduction.
        for (exponent in listOf(-600, -100, 0, 100, 600)) {
            val unit = Math.scalb(1.0, exponent)
            for (lead in listOf(Complex.ofReal(unit), Complex.ofImag(unit))) {
                val linear = DurandKernerRoots.findRoots(listOf(lead * -2.0, lead))
                assertTrue((linear.single() - Complex.ofReal(2.0)).abs() <= 1e-12)
                val roots = DurandKernerRoots.findRoots(listOf(lead * -6.0, lead, lead))
                assertTrue(roots.any { (it - Complex.ofReal(2.0)).abs() <= 1e-12 })
                assertTrue(roots.any { (it + Complex.ofReal(3.0)).abs() <= 1e-12 })
            }
        }
    }
}
