package calabi.algebra

/** Kernel basis from free coordinates in a checked reduced matrix. */
fun studyKernel(reduction: StudyReduction): List<List<Rational>> {
    val r = reduction.reduced
    return (0 until r.columnCount).filter { it !in reduction.pivots }.map { free ->
        List(r.columnCount) { column ->
            when {
                column == free -> Rational.ONE
                column in reduction.pivots -> -r[reduction.pivots.indexOf(column),free]
                else -> Rational.ZERO
            }
        }
    }
}

internal fun studyColumns(dimension: Int, columns: List<List<Rational>>): StudyMatrix {
    require(columns.all { it.size == dimension })
    return StudyMatrix(dimension,columns.size,List(dimension) { i -> columns.map { it[i] } })
}

internal fun studyColumn(m: StudyMatrix, j: Int): List<Rational> = m.rows.map { it[j] }

internal fun studyApply(m: StudyMatrix, v: List<Rational>): List<Rational>? {
    require(v.size == m.columnCount)
    val result = mutableListOf<Rational>()
    for (row in m.rows) {
        var value = Rational.ZERO
        for (i in row.indices) {
            value += row[i] * v[i]
            if (!StudyMatrix.bounded(value)) return null
        }
        result.add(value)
    }
    return result
}

data class StudyHomology(val middleDimension: Int, val outboundRank: Int, val inboundRank: Int,
    val imageBasis: List<List<Rational>>, val cycles: List<List<Rational>>, val stepsUsed: Int) {
    val dimension: Int get() = cycles.size
}

sealed interface StudyChainResult {
    data class Exact(val value: StudyHomology) : StudyChainResult
    data class NotChain(val targetRow: Int, val sourceColumn: Int, val entry: Rational) : StudyChainResult
    data object Bounded : StudyChainResult
}

/** Computes ker(outbound)/im(inbound) over Q using finite exact algebra.
 * The step budget is shared by all reductions. A nonzero composition entry
 * gives a concrete contradiction; coefficient exhaustion returns Bounded.
 */
fun finiteChainHomology(outbound: StudyMatrix, inbound: StudyMatrix,
    maxSteps: Int = 4096): StudyChainResult {
    require(outbound.columnCount == inbound.rowCount)
    require(maxSteps in 0..4096)
    for (j in 0 until inbound.columnCount) {
        val product = studyApply(outbound,studyColumn(inbound,j)) ?: return StudyChainResult.Bounded
        for ((i,x) in product.withIndex()) if (x != Rational.ZERO)
            return StudyChainResult.NotChain(i,j,x)
    }
    var remaining = maxSteps
    fun reduce(matrix: StudyMatrix): StudyReduction? {
        val r = reduceStudyMatrix(matrix,remaining) ?: return null
        remaining -= r.steps.size
        return r
    }
    val out = reduce(outbound) ?: return StudyChainResult.Bounded
    val inc = reduce(inbound) ?: return StudyChainResult.Bounded
    val image = inc.pivots.map { studyColumn(inbound,it) }
    val kernel = studyKernel(out)
    val spans = image.toMutableList()
    val cycles = mutableListOf<List<Rational>>()
    for (v in kernel) {
        if (spans.size == kernel.size) break
        val combined = reduce(studyColumns(outbound.columnCount,spans + listOf(v)))
            ?: return StudyChainResult.Bounded
        if (combined.rank > spans.size) {
            spans.add(v)
            cycles.add(v)
        }
    }
    check(spans.size == kernel.size && cycles.size == outbound.columnCount - out.rank - inc.rank)
    return StudyChainResult.Exact(StudyHomology(outbound.columnCount,out.rank,inc.rank,image,cycles,maxSteps-remaining))
}
