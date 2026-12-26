package calabi.algebra

/** Dimension-explicit matrices over Q for a bounded, abstract algebra study.
 * Empty source/target spaces retain their dimensions. No floating point.
 */
data class StudyMatrix(val rowCount: Int, val columnCount: Int, val rows: List<List<Rational>>) {
    init {
        require(rowCount in 0..32 && columnCount in 0..32)
        require(rows.size == rowCount && rows.all { it.size == columnCount })
        require(rows.flatten().all { it == Rational.of(it.num, it.den) && bounded(it) })
    }

    operator fun get(i: Int, j: Int): Rational = rows[i][j]

    companion object {
        internal fun bounded(x: Rational): Boolean = x.num.abs().bitLength() <= 4096 && x.den.bitLength() <= 4096
        fun integers(rowCount: Int, columnCount: Int, entries: List<Int>): StudyMatrix {
            require(rowCount in 0..32 && columnCount in 0..32 && entries.size == rowCount * columnCount)
            return StudyMatrix(rowCount, columnCount,
                List(rowCount) { i -> List(columnCount) { j -> Rational.of(entries[i * columnCount + j]) } })
        }
        fun zero(rowCount: Int, columnCount: Int): StudyMatrix {
            require(rowCount in 0..32 && columnCount in 0..32)
            return integers(rowCount, columnCount, List(rowCount * columnCount) { 0 })
        }
    }
}

sealed interface StudyRowStep {
    data class Swap(val first: Int, val second: Int) : StudyRowStep
    data class Scale(val row: Int, val factor: Rational) : StudyRowStep
    data class Add(val target: Int, val source: Int, val factor: Rational) : StudyRowStep
}

data class StudyReduction(val reduced: StudyMatrix, val pivots: List<Int>, val steps: List<StudyRowStep>) {
    val rank: Int get() = pivots.size
}

/** Returns null on an explicit step or coefficient bound, never a partial rank. */
fun reduceStudyMatrix(input: StudyMatrix, maxSteps: Int = 4096): StudyReduction? {
    require(maxSteps in 0..4096)
    val rows = input.rows.map { it.toMutableList() }.toMutableList()
    val steps = mutableListOf<StudyRowStep>()
    val pivots = mutableListOf<Int>()
    fun append(step: StudyRowStep): Boolean {
        if (steps.size >= maxSteps) return false
        steps.add(step)
        return true
    }
    var destination = 0
    for (column in 0 until input.columnCount) {
        if (destination == input.rowCount) break
        val pivot = (destination until input.rowCount).firstOrNull { rows[it][column] != Rational.ZERO } ?: continue
        if (pivot != destination) {
            if (!append(StudyRowStep.Swap(destination, pivot))) return null
            val old = rows[destination]
            rows[destination] = rows[pivot]
            rows[pivot] = old
        }
        val value = rows[destination][column]
        if (value != Rational.ONE) {
            val factor = value.inv()
            if (!append(StudyRowStep.Scale(destination, factor))) return null
            val scaled = rows[destination].map { it * factor }
            if (!scaled.all({ StudyMatrix.bounded(it) })) return null
            rows[destination] = scaled.toMutableList()
        }
        for (i in 0 until input.rowCount) {
            if (i == destination) continue
            val factor = -rows[i][column]
            if (factor == Rational.ZERO) continue
            if (!append(StudyRowStep.Add(i, destination, factor))) return null
            val updated = rows[i].mapIndexed { j, entry -> entry + factor * rows[destination][j] }
            if (!updated.all({ StudyMatrix.bounded(it) })) return null
            rows[i] = updated.toMutableList()
        }
        pivots.add(column)
        destination++
    }
    return StudyReduction(StudyMatrix(input.rowCount, input.columnCount, rows.map { it.toList() }),
        pivots.toList(), steps.toList())
}
