package calabi.sampling

import calabi.algebra.Complex
import calabi.algebra.HomogeneousPoint
import calabi.manifold.QuinticThreefold
import org.junit.jupiter.api.Test
import kotlin.test.assertEquals

class WeightedIntegralTest {
    @Test
    fun weightedIntegrationRetainsFiniteRatiosAtExtremeWeights() {
        val integrator = MonteCarloIntegrator(QuinticThreefold(), seed = 37L)
        val point = HomogeneousPoint(listOf(Complex.ONE, -Complex.ONE, Complex.ZERO, Complex.ZERO, Complex.ZERO))
        val huge = listOf(SampledPoint(point, Double.MAX_VALUE), SampledPoint(point, Double.MAX_VALUE))
        val expected = Complex(2.0, -3.0)
        assertEquals(expected, integrator.integrate(huge) { expected })
        assertEquals(Double.MAX_VALUE, integrator.estimateVolume(huge))
        val tiny = listOf(SampledPoint(point, Double.MIN_VALUE), SampledPoint(point, Double.MIN_VALUE))
        val small = Complex(0.25, -0.25)
        assertEquals(small, integrator.integrate(tiny) { small })
        assertEquals(Double.MIN_VALUE, integrator.estimateVolume(tiny))
    }
    @Test
    fun weightedIntegrationPreservesResidualAcrossCancellation() {
        val integrator = MonteCarloIntegrator(QuinticThreefold(), seed = 37L)
        val point = HomogeneousPoint(listOf(Complex.ONE, -Complex.ONE, Complex.ZERO, Complex.ZERO, Complex.ZERO))
        val values = listOf(Complex(1e16, -1e16), Complex(1.0, -2.0), Complex(-1e16, 1e16))
        val permutations = listOf(listOf(0, 1, 2), listOf(0, 2, 1), listOf(1, 0, 2),
            listOf(1, 2, 0), listOf(2, 0, 1), listOf(2, 1, 0))
        val points = List(3) { SampledPoint(point, 1.0) }
        for (order in permutations) {
            var calls = 0
            val actual = integrator.integrate(points) { values[order[calls++]] }
            assertEquals(3, calls)
            assertEquals(1.0 / 3.0, actual.re, 0.0, "real residual order=$order")
            assertEquals(-2.0 / 3.0, actual.im, 0.0, "imaginary residual order=$order")
        }
    }
    @Test
    fun compensatedIntegralMatchesExactFiniteResidualUnderDifferentScales() {
        val integrator = MonteCarloIntegrator(QuinticThreefold(), seed = 37L)
        val point = HomogeneousPoint(listOf(Complex.ONE, -Complex.ONE, Complex.ZERO, Complex.ZERO, Complex.ZERO))
        for (scale in doubleArrayOf(1.0, 1e10, 1e-10)) {
            val values = listOf(Complex(1e16 * scale, -1e16 * scale),
                Complex(scale, 3.0 * scale), Complex(-1e16 * scale, 1e16 * scale))
            var calls = 0
            val actual = integrator.integrate(List(3) { SampledPoint(point, 1.0) }) { values[calls++] }
            assertEquals(scale / 3.0, actual.re, kotlin.math.abs(scale) * 1e-15)
            assertEquals(scale, actual.im, kotlin.math.abs(scale) * 1e-15)
            assertEquals(3, calls)
        }
    }
}
