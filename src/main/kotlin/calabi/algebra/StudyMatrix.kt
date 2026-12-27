package calabi.algebra

import java.math.BigInteger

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


/** One exact unit equalization of a sorted, bounded abstract integer vector. */
data class StudyEqualizationStep(val before: List<Int>, val donor: Int, val recipient: Int, val after: List<Int>)

/** Construct a sequence of unit transfers from a majorizing vector to its
 * target multiset. Every transfer preserves the integer sum and strictly
 * decreases the square sum. Null means the top-prefix condition fails;
 * finite bounded synthetic algebra only, not a real allocation policy.
 */
fun studyEqualization(source: List<Int>, target: List<Int>): List<StudyEqualizationStep>? {
    require(source.size in 1..8 && source.size == target.size)
    require((source + target).all { it in 0..64 } && source.sum() == target.sum())
    var x = source.sortedDescending()
    val y = target.sortedDescending()
    var gap = 0
    for (i in x.indices) {
        gap += x[i] - y[i]
        if (gap < 0) return null
    }
    val result = mutableListOf<StudyEqualizationStep>()
    while (x != y) {
        val i = x.indices.first { x[it] != y[it] }
        check(x[i] > y[i])
        val j = (i+1 until x.size).first { x[it] < y[it] }
        check(x[i] - x[j] >= 2)
        val next = x.toMutableList()
        next[i] -= 1
        next[j] += 1
        val sorted = next.sortedDescending()
        check(sorted.indices.sumOf { kotlin.math.abs(sorted[it] - y[it]) } <
              x.indices.sumOf { kotlin.math.abs(x[it] - y[it]) })
        result.add(StudyEqualizationStep(x, i, j, sorted))
        x = sorted
    }
    return result
}


/** A nonzero finite difference contradicts a claimed degree bound on
 * consecutive abstract rational samples. This is a finite consistency
 * witness, not a guarantee about samples outside the observed prefix.
 */
data class StudyDegreeObstruction(val start: Int, val order: Int, val difference: Rational)

fun studyDegreeObstruction(samples: List<Rational>, degree: Int): StudyDegreeObstruction? {
    require(samples.size in 1..32 && degree in 0..31)
    require(samples.all { it == Rational.of(it.num, it.den) && StudyMatrix.bounded(it) })
    if (degree >= samples.lastIndex) return null
    var row = samples.toList()
    repeat(degree + 1) { row = row.zipWithNext { a,b -> b-a } }
    val start = row.indexOfFirst { it != Rational.ZERO }
    return if (start < 0) null else StudyDegreeObstruction(start, degree+1, row[start])
}


/** Exact vertexwise closed-walk profiles of an abstract simple graph.
 * Sorted multiset is independent of vertex labels; its sum at each
 * order is the corresponding trace. This refines trace moments but
 * is not a complete graph-isomorphism invariant.
 */
data class StudyWalkProfile(
    val vertexProfiles: List<List<BigInteger>>,
    val traces: List<BigInteger>
)

fun studyClosedWalkProfile(adjacency: List<List<Int>>, order: Int): StudyWalkProfile {
    val n = adjacency.size
    require(n in 0..12 && order in 0..32)
    require(adjacency.all { row -> row.size == n && row.all { it in 0..1 } })
    require((0 until n).all { i -> adjacency[i][i] == 0 &&
        (0 until n).all { j -> adjacency[i][j] == adjacency[j][i] } })
    val profiles = List(n) { mutableListOf<BigInteger>() }
    val traces = mutableListOf<BigInteger>()
    var power = List(n) { i -> List(n) { j -> if (i == j) BigInteger.ONE else BigInteger.ZERO } }
    repeat(order) {
        power = List(n) { i -> List(n) { j ->
            (0 until n).filter { k -> adjacency[k][j] == 1 }
                .fold(BigInteger.ZERO) { total, k -> total + power[i][k] }
        } }
        var trace = BigInteger.ZERO
        for (i in 0 until n) {
            profiles[i].add(power[i][i])
            trace += power[i][i]
        }
        traces.add(trace)
    }
    val ordered = profiles.map { it.toList() }.sortedWith(Comparator { x, y ->
        val different = x.indices.firstOrNull { x[it] != y[it] }
        if (different == null) 0 else x[different].compareTo(y[different])
    })
    return StudyWalkProfile(ordered, traces.toList())
}


/** Exact counts of (not necessarily induced) undirected triangle,
 * four-cycle and four-clique motifs in a small synthetic graph.
 * Common neighbors are counted by vertex and edge, not eigenvalues.
 */
data class StudyGraphMotifs(val triangles: Long, val fourCycles: Long, val fourCliques: Long)

fun studyGraphMotifs(adjacency: List<List<Int>>): StudyGraphMotifs {
    val n = adjacency.size
    require(n in 0..32 && adjacency.all { row -> row.size == n && row.all { it in 0..1 } })
    require((0 until n).all { i -> adjacency[i][i] == 0 &&
        (0 until n).all { j -> adjacency[i][j] == adjacency[j][i] } })
    var triangleMass = 0L
    var cycleMass = 0L
    var cliqueMass = 0L
    for (i in 0 until n) for (j in i+1 until n) {
        val common = (0 until n).filter { k -> adjacency[i][k] == 1 && adjacency[j][k] == 1 }
        cycleMass += common.size.toLong() * (common.size - 1) / 2
        if (adjacency[i][j] == 1) {
            triangleMass += common.size
            for (u in common.indices) for (v in u+1 until common.size) {
                cliqueMass += adjacency[common[u]][common[v]]
            }
        }
    }
    // Triangle: 3 edges. Four-cycle: 2 pairs of opposite vertices.
    // Four-clique: 6 choices of an edge with its other two adjacent neighbors.
    check(triangleMass % 3L == 0L && cycleMass % 2L == 0L && cliqueMass % 6L == 0L)
    return StudyGraphMotifs(triangleMass / 3, cycleMass / 2, cliqueMass / 6)
}
