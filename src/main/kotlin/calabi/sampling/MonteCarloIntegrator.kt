package calabi.sampling

import calabi.algebra.Complex
import calabi.algebra.HomogeneousPoint
import calabi.geometry.PoincareResidue
import calabi.manifold.CalabiYauManifold
import calabi.manifold.QuinticThreefold
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.async
import kotlinx.coroutines.awaitAll
import kotlinx.coroutines.runBlocking
import kotlin.random.Random
import java.math.BigDecimal
import java.math.MathContext

private class CompensatedSum {
    var sum = 0.0
        private set
    private var residual = 0.0

    fun add(value: Double) {
        val next = sum + value
        residual += if (kotlin.math.abs(sum) >= kotlin.math.abs(value))
            (sum - next) + value else (value - next) + sum
        sum = next
    }

    fun value(): Double = sum + residual
}

/**
 * MonteCarloIntegrator performs numerical integration over a Calabi-Yau manifold
 * with respect to the unique Calabi-Yau volume form dmu_{CY} = Omega ^ bar{Omega}.
 *
 * Employs importance sampling via the Fubini-Study measure on Gr(2, n+2) with
 * Radon-Nikodym weight corrections:
 *
 *   int_X f(x) dmu_{CY} = (1 / N) * sum_{i=1}^N f(x_i) * w(x_i)
 */
class MonteCarloIntegrator(
    val manifold: QuinticThreefold,
    val seed: Long = 42L
) {
    val sampler = LineIntersectionSampler(manifold.polynomial, manifold.ambientSpace)
    val poincareResidue = manifold.poincareResidue

    /**
     * Generates a collection of points equipped with local Calabi-Yau Radon-Nikodym weights.
     */
    fun sampleWeightedPoints(count: Int): List<SampledPoint> {
        val rawPoints = sampler.samplePoints(count, Random(seed))
        val weighted = ArrayList<SampledPoint>(rawPoints.size)
        for (pt in rawPoints) {
            val affine = pt.toAffineCoordinates()
            val w = poincareResidue.localMeasureWeight(affine)
            if (w.isFinite() && w > 0.0) {
                weighted.add(SampledPoint(pt, w))
            }
        }
        return weighted
    }

    /**
     * Parallel sampling of weighted points using Kotlin Coroutines across all available CPU cores.
     */
    fun sampleWeightedPointsParallel(count: Int, numChunks: Int = Runtime.getRuntime().availableProcessors()): List<SampledPoint> = runBlocking {
        val perChunk = (count + numChunks - 1) / numChunks
        val deferreds = (0 until numChunks).map { chunkIdx ->
            async(Dispatchers.Default) {
                val chunkSampler = LineIntersectionSampler(manifold.polynomial, manifold.ambientSpace)
                val rng = Random(seed + chunkIdx * 10007L)
                val pts = chunkSampler.samplePoints(perChunk, rng)
                val list = ArrayList<SampledPoint>(pts.size)
                for (pt in pts) {
                    val affine = pt.toAffineCoordinates()
                    val w = poincareResidue.localMeasureWeight(affine)
                    if (w.isFinite() && w > 0.0) {
                        list.add(SampledPoint(pt, w))
                    }
                }
                list
            }
        }
        deferreds.awaitAll().flatten().take(count)
    }

    /**
     * Integrates a scalar complex function f: X -> C over the Calabi-Yau manifold.
     */
    fun integrate(
        points: List<SampledPoint>,
        f: (HomogeneousPoint) -> Complex
    ): Complex {
        require(points.isNotEmpty()) { "Point set cannot be empty for integration" }
        require(points.all { it.weight.isFinite() && it.weight >= 0.0 } &&
            points.any { it.weight > 0.0 }) { "Integration weights must be finite, nonnegative and have positive mass" }
        val realSum = CompensatedSum()
        val imaginarySum = CompensatedSum()
        val weights = CompensatedSum()
        var lostSmallProduct = false
        val evaluated = ArrayList<Complex>(points.size)
        for (sp in points) {
            val fVal = f(sp.point)
            evaluated.add(fVal)
            val product = fVal * sp.weight
            if (sp.weight > 0.0 &&
                ((fVal.re != 0.0 && kotlin.math.abs(product.re) < java.lang.Double.MIN_NORMAL) ||
                 (fVal.im != 0.0 && kotlin.math.abs(product.im) < java.lang.Double.MIN_NORMAL))) {
                lostSmallProduct = true
            }
            realSum.add(product.re)
            imaginarySum.add(product.im)
            weights.add(sp.weight)
        }
        val ordinary = Complex(realSum.sum, imaginarySum.sum) / weights.sum
        if (evaluated.any { !it.re.isFinite() || !it.im.isFinite() }) return ordinary
        val totalWeight = weights.value()
        if (!lostSmallProduct && totalWeight.isFinite() && totalWeight > 0.0) {
            val compensated = Complex(realSum.value(), imaginarySum.value()) / totalWeight
            if (compensated.re.isFinite() && compensated.im.isFinite()) return compensated
        }
        // Rare overflow or subnormal products: accumulate the represented
        // operands exactly before dividing. Do not call the integrand twice.
        var exactWeight = BigDecimal.ZERO
        var exactRe = BigDecimal.ZERO
        var exactIm = BigDecimal.ZERO
        for ((i, sp) in points.withIndex()) {
            val weight = BigDecimal(sp.weight)
            exactWeight = exactWeight.add(weight)
            exactRe = exactRe.add(BigDecimal(evaluated[i].re).multiply(weight))
            exactIm = exactIm.add(BigDecimal(evaluated[i].im).multiply(weight))
        }
        return Complex(exactRe.divide(exactWeight, MathContext.DECIMAL128).toDouble(),
            exactIm.divide(exactWeight, MathContext.DECIMAL128).toDouble())
    }

    /**
     * Total volume of the manifold estimated via Monte Carlo:
     * Vol(X) = (1/N) * sum_{i=1}^N w(x_i).
     */
    fun estimateVolume(points: List<SampledPoint>): Double {
        if (points.isEmpty()) return 0.0
        require(points.all { it.weight.isFinite() && it.weight >= 0.0 }) { "Volume weights must be finite and nonnegative" }
        val sum = points.sumOf { it.weight }
        if (sum.isFinite()) return sum / points.size
        val exact = points.fold(BigDecimal.ZERO) { acc, point -> acc.add(BigDecimal(point.weight)) }
        return exact.divide(BigDecimal(points.size), MathContext.DECIMAL128).toDouble()
    }
}
