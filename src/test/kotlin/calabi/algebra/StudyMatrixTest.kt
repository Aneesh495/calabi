package calabi.algebra

import org.junit.jupiter.api.Test
import kotlin.test.assertEquals
import kotlin.test.assertNull
import kotlin.test.assertNotNull
import kotlin.test.assertTrue
import kotlin.test.assertFailsWith
import java.math.BigInteger

class StudyMatrixTest {
    @Test
    fun rankMatchesEveryTwoByThreeTernaryMinorOracle() {
        for (code in 0 until 729) {
            var value = code
            val cells = List(6) { val digit = value % 3 - 1; value /= 3; digit }
            val expected = if ((0..2).any { i -> (i+1..2).any { j ->
                cells[i] * cells[3+j] != cells[j] * cells[3+i]
            } }) 2 else if (cells.any { it != 0 }) 1 else 0
            val outcome = assertNotNull(reduceStudyMatrix(StudyMatrix.integers(2,3,cells)))
            assertEquals(expected, outcome.rank, "code=$code")
            outcome.pivots.forEachIndexed { i, col ->
                assertEquals(Rational.ONE,outcome.reduced[i,col])
                for (row in 0..1) if (row != i) assertEquals(Rational.ZERO,outcome.reduced[row,col])
            }
        }
    }

    @Test
    fun rationalRowScalingSwapAndAdditionAreExact() {
        val matrix = StudyMatrix(2,3,listOf(
            listOf(Rational.ZERO, Rational.of(2,3), Rational.of(4,3)),
            listOf(Rational.of(3,2), Rational.of(1,2), Rational.of(2,1))))
        val result = assertNotNull(reduceStudyMatrix(matrix))
        assertEquals(2, result.rank)
        assertEquals(listOf(0,1), result.pivots)
        assertEquals(StudyMatrix(2,3,listOf(listOf(Rational.ONE,Rational.ZERO,Rational.of(2,3)),
                listOf(Rational.ZERO,Rational.ONE,Rational.of(2)))), result.reduced)
        assertTrue(result.steps.any { it is StudyRowStep.Swap })
        assertTrue(result.steps.any { it is StudyRowStep.Scale })
        assertTrue(result.steps.any { it is StudyRowStep.Add })
    }

    @Test
    fun exactBudgetAndZeroDimensionalSpaces() {
        val matrix=StudyMatrix.integers(2,2,listOf(0,2,1,1))
        val full=assertNotNull(reduceStudyMatrix(matrix))
        assertTrue(full.steps.isNotEmpty())
        assertNull(reduceStudyMatrix(matrix, full.steps.size-1))
        assertEquals(full, reduceStudyMatrix(matrix, full.steps.size))
        for ((r,c) in listOf(0 to 0, 0 to 4, 4 to 0)) {
            val z=StudyMatrix.zero(r,c)
            val reduced=assertNotNull(reduceStudyMatrix(z,0))
            assertEquals(0,reduced.rank)
            assertEquals(z,reduced.reduced)
        }
    }
    @Test
    fun exactUnitTransfersReplayEveryBoundedMajorizationPair() {
        fun samples(n: Int, lo: Int): List<List<Int>> =
            if (n == 0) listOf(emptyList()) else (lo..6).flatMap { x ->
                samples(n-1,x).map { listOf(x) + it }
            }
        var pairs=0
        var reachable=0
        var maxSteps=0
        for (n in 1..5) for (group in samples(n,0).groupBy { it.sum() }.values)
            for (a in group) for (b in group) {
                pairs++
                val expected = (1..n).all { k -> a.takeLast(k).sum() >= b.takeLast(k).sum() }
                val trace = studyEqualization(a,b)
                assertEquals(expected, trace != null)
                if (trace == null) continue
                reachable++
                maxSteps=maxOf(maxSteps, trace.size)
                var state=a.sortedDescending()
                for (step in trace) {
                    assertEquals(state,step.before)
                    val next=state.toMutableList()
                    val oldSquare=state.sumOf { it*it }
                    assertTrue(next[step.donor] - next[step.recipient] >= 2)
                    next[step.donor] -= 1
                    next[step.recipient] += 1
                    assertEquals(next.sortedDescending(),step.after)
                    assertEquals(a.sum(),step.after.sum())
                    assertTrue(step.after.sumOf { it*it } < oldSquare)
                    state=step.after
                }
                assertEquals(b.sortedDescending(),state)
            }
        assertEquals(13933,pairs)
        assertEquals(6367,reachable)
        assertEquals(6,maxSteps)
        assertNull(studyEqualization(listOf(0,3,3),listOf(1,1,4)))
        assertNull(studyEqualization(listOf(1,1,4),listOf(0,3,3)))
    }


    @Test
    fun finiteDegreeObstructionAgreesWithExactVandermondeConsistency() {
        var checked=0
        var inconsistent=0
        for (mask in 0 until 625) {
            var m=mask
            val samples=List(4) { val x=m%5-2; m/=5; Rational.of(x) }
            for (degree in 0..3) {
                val matrix=StudyMatrix(4,degree+2,List(4) { i ->
                    List(degree+1) { j -> Rational.of(i).pow(j) } + samples[i]
                })
                val r=assertNotNull(reduceStudyMatrix(matrix))
                val expected=r.pivots.contains(degree+1)
                val witness=studyDegreeObstruction(samples,degree)
                assertEquals(expected,witness!=null)
                checked++
                if (witness!=null) {
                    inconsistent++
                    val direct=(0..witness.order).fold(Rational.ZERO) { total,k ->
                        val sign=if ((witness.order-k)%2==0) 1 else -1
                        total + samples[witness.start+k] *
                            Rational.of(Rational.binomial(witness.order,k),java.math.BigInteger.ONE) * sign
                    }
                    assertEquals(direct,witness.difference)
                    assertTrue(direct!=Rational.ZERO)
                }
            }
        }
        assertEquals(2500,checked)
        assertTrue(inconsistent>0)
        val a=listOf(1,-1,-2,-2).map { Rational.of(it) }
        assertNull(studyDegreeObstruction(a,2))
        assertNull(studyDegreeObstruction(a+Rational.of(-1),2))
        assertNotNull(studyDegreeObstruction(a+Rational.ZERO,2))
    }

    @Test
    fun closedWalkVertexProfilesRefineTracesWithLiteralGraphOracle() {
        fun graph(n: Int, mask: Int): List<List<Int>> {
            val a = List(n) { MutableList(n) { 0 } }
            var bit = 0
            for (i in 0 until n) for (j in i+1 until n) {
                val edge = (mask shr bit++) and 1
                a[i][j] = edge
                a[j][i] = edge
            }
            return a
        }
        fun count(a: List<List<Int>>, root: Int, v: Int, remaining: Int): Int {
            if (remaining == 0) return if (v == root) 1 else 0
            return a.indices.filter { a[v][it] == 1 }.sumOf { count(a,root,it,remaining-1) }
        }
        var cases = 0
        var controls = 0
        for (n in 0..5) for (mask in 0 until (1 shl (n*(n-1)/2))) {
            val a = graph(n, mask)
            val literal = (0 until n).map { v -> (1..5).map { k ->
                BigInteger.valueOf(count(a,v,v,k).toLong())
            } }
            val profile = studyClosedWalkProfile(a, 5)
            assertEquals(literal.groupingBy { it }.eachCount(),
                profile.vertexProfiles.groupingBy { it }.eachCount())
            for (k in 0 until 5) {
                assertEquals(literal.fold(BigInteger.ZERO) { sum, row -> sum + row[k] },
                    profile.traces[k])
                controls++
            }
            val reversed = a.reversed().map { it.reversed() }
            assertEquals(profile, studyClosedWalkProfile(reversed, 5))
            cases++
        }
        assertEquals(1100,cases)
        assertEquals(5500,controls)
        val star = studyClosedWalkProfile(graph(5,15), 32)
        val cycle = studyClosedWalkProfile(graph(5,54), 32)
        assertEquals(star.traces, cycle.traces)
        assertTrue(star.vertexProfiles != cycle.vertexProfiles)
        assertEquals(BigInteger.valueOf(2).pow(33), star.traces.last())
        assertEquals(emptyList(), studyClosedWalkProfile(graph(0,0),0).vertexProfiles)
        assertFailsWith<IllegalArgumentException> { studyClosedWalkProfile(listOf(listOf(1)),3) }
        assertFailsWith<IllegalArgumentException> { studyClosedWalkProfile(listOf(listOf(0,1),listOf(0,0)),3) }
        assertFailsWith<IllegalArgumentException> { studyClosedWalkProfile(graph(2,1),33) }
    }

    @Test
    fun commonNeighborMotifsMatchLiteralSubsetsAndRefineCospectralGraphs() {
        fun graph(n: Int, mask: Int): List<List<Int>> {
            val a = List(n) { MutableList(n) { 0 } }
            var bit = 0
            for (i in 0 until n) for (j in i+1 until n) {
                val e = (mask shr bit++) and 1
                a[i][j] = e
                a[j][i] = e
            }
            return a
        }
        var cases = 0
        var triangles = 0L
        var cycles = 0L
        var cliques = 0L
        for (n in 0..5) for (mask in 0 until (1 shl (n*(n-1)/2))) {
            val a = graph(n,mask)
            var t = 0L
            var c = 0L
            var k = 0L
            for (i in 0 until n) for (j in i+1 until n) for (l in j+1 until n) {
                if (a[i][j]*a[j][l]*a[l][i] == 1) t++
                for (m in l+1 until n) {
                    c += a[i][j]*a[j][l]*a[l][m]*a[m][i]
                    c += a[i][j]*a[j][m]*a[m][l]*a[l][i]
                    c += a[i][l]*a[l][j]*a[j][m]*a[m][i]
                    k += a[i][j]*a[i][l]*a[i][m]*a[j][l]*a[j][m]*a[l][m]
                }
            }
            assertEquals(StudyGraphMotifs(t,c,k),studyGraphMotifs(a))
            triangles += t; cycles += c; cliques += k; cases++
        }
        assertEquals(1100,cases)
        assertEquals(1313L,triangles)
        assertEquals(972L,cycles)
        assertEquals(81L,cliques)
        val rook = List(16) { i -> List(16) { j ->
            if (i != j && (i/4 == j/4 || i%4 == j%4)) 1 else 0
        } }
        val differences = setOf(1 to 0, 3 to 0, 0 to 1, 0 to 3, 1 to 1, 3 to 3)
        val shrikhande = List(16) { i -> List(16) { j ->
            if (((i/4-j/4+4)%4 to (i%4-j%4+4)%4) in differences) 1 else 0
        } }
        assertEquals(8L, studyGraphMotifs(rook).fourCliques)
        assertEquals(0L, studyGraphMotifs(shrikhande).fourCliques)
        assertEquals(studyGraphMotifs(rook).triangles,studyGraphMotifs(shrikhande).triangles)
        assertEquals(studyGraphMotifs(rook).fourCycles,studyGraphMotifs(shrikhande).fourCycles)
        assertFailsWith<IllegalArgumentException> { studyGraphMotifs(listOf(listOf(1))) }
    }
}
