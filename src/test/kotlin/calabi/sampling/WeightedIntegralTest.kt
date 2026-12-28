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
}
