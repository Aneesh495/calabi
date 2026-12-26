package calabi.algebra

enum class StudyProofStatus { VERIFIED, REJECTED, BOUNDED }

/** Independent row-operation replay. It never calls row reduction. */
fun replayStudyRows(input: StudyMatrix, steps: List<StudyRowStep>,
    maxSteps: Int = 4096): StudyMatrix? {
    require(maxSteps in 0..4096 && steps.size <= maxSteps)
    var rows = input.rows.map { it.toList() }
    for (step in steps) {
        val next = when (step) {
            is StudyRowStep.Swap -> {
                require(step.first in rows.indices && step.second in rows.indices && step.first!=step.second)
                rows.mapIndexed { i, v -> when(i) {
                    step.first -> rows[step.second]
                    step.second -> rows[step.first]
                    else -> v
                } }
            }
            is StudyRowStep.Scale -> {
                require(step.row in rows.indices && step.factor!=Rational.ZERO &&
                    step.factor==Rational.of(step.factor.num,step.factor.den) && StudyMatrix.bounded(step.factor))
                rows.mapIndexed { i,v -> if (i==step.row) v.map { x -> x*step.factor } else v }
            }
            is StudyRowStep.Add -> {
                require(step.target in rows.indices && step.source in rows.indices && step.target!=step.source &&
                    step.factor==Rational.of(step.factor.num,step.factor.den) && StudyMatrix.bounded(step.factor))
                rows.mapIndexed { i,v -> if(i==step.target)
                    v.zip(rows[step.source]).map { (a,b) -> a+b*step.factor } else v }
            }
        }
        if (next.flatten().any { !StudyMatrix.bounded(it) }) return null
        rows=next
    }
    return StudyMatrix(input.rowCount,input.columnCount,rows)
}

fun verifyStudyReduction(input: StudyMatrix, proof: StudyReduction,
    maxSteps: Int = 4096): StudyProofStatus {
    require(maxSteps in 0..4096)
    if(proof.steps.size>maxSteps) return StudyProofStatus.BOUNDED
    val actual = try { replayStudyRows(input,proof.steps,maxSteps) }
        catch (_: IllegalArgumentException) { return StudyProofStatus.REJECTED }
        ?: return StudyProofStatus.BOUNDED
    if (actual != proof.reduced) return StudyProofStatus.REJECTED
    val pivots=mutableListOf<Int>()
    var zeroSeen=false
    for (i in 0 until actual.rowCount) {
        val first=actual.rows[i].indexOfFirst { it!=Rational.ZERO }
        if(first<0) { zeroSeen=true; continue }
        if(zeroSeen || (pivots.isNotEmpty() && first<=pivots.last()) ||
            actual[i,first]!=Rational.ONE ||
            (0 until actual.rowCount).any { it!=i && actual[it,first]!=Rational.ZERO })
            return StudyProofStatus.REJECTED
        pivots.add(first)
    }
    return if(pivots==proof.pivots) StudyProofStatus.VERIFIED else StudyProofStatus.REJECTED
}

data class StudyChainProof(val homology: StudyHomology,
    val outbound: StudyReduction, val inbound: StudyReduction,
    val span: StudyReduction, val dualCycles: List<List<Rational>>)

/** The producer derives dual rows from the span reduction's invertible row
 * operations; each dual is zero on the image and one on its own cycle. */
fun certifyStudyChain(out: StudyMatrix, inc: StudyMatrix, maxSteps: Int = 4096): StudyChainProof? {
    val h=(finiteChainHomology(out,inc,maxSteps) as? StudyChainResult.Exact)?.value ?: return null
    var remaining=maxSteps-h.stepsUsed
    fun r(m:StudyMatrix):StudyReduction? {
        val result=reduceStudyMatrix(m,remaining) ?: return null
        remaining-=result.steps.size
        return result
    }
    val a=r(out) ?: return null
    val b=r(inc) ?: return null
    val span=r(studyColumns(h.middleDimension,h.imageBasis+h.cycles)) ?: return null
    val n=h.middleDimension
    val identity=StudyMatrix.integers(n,n,List(n*n) { if(it/n==it%n)1 else 0 })
    val transform=replayStudyRows(identity,span.steps) ?: return null
    val dual=transform.rows.drop(h.inboundRank).take(h.dimension)
    return StudyChainProof(h,a,b,span,dual)
}

private fun dot(a:List<Rational>,b:List<Rational>):Rational? {
    if(a.size!=b.size) return null
    var value=Rational.ZERO
    for(i in a.indices) {
        value+=a[i]*b[i]
        if(!StudyMatrix.bounded(value)) return null
    }
    return value
}

/** Independent certificate checker: invertible row replay establishes ranks;
 * explicit cycle membership, span rank and dual pairings establish a basis
 * of the quotient. No call to the producer or elimination routine.
 */
fun verifyStudyChain(out: StudyMatrix, inc: StudyMatrix, proof: StudyChainProof,
    maxSteps: Int = 4096): StudyProofStatus {
    require(maxSteps in 0..4096)
    if(out.columnCount!=inc.rowCount) return StudyProofStatus.REJECTED
    val h=proof.homology
    val n=out.columnCount
    if(h.middleDimension!=n || h.outboundRank !in 0..n ||
        h.inboundRank !in 0..n || h.outboundRank+h.inboundRank>n ||
        h.cycles.size!=n-h.outboundRank-h.inboundRank ||
        h.imageBasis.size!=h.inboundRank || proof.dualCycles.size!=h.dimension ||
        (h.imageBasis+h.cycles+proof.dualCycles).any { v ->
            v.size!=n || v.any { it!=Rational.of(it.num,it.den) || !StudyMatrix.bounded(it) }
        }) return StudyProofStatus.REJECTED
    var remaining=maxSteps
    for ((m,r) in listOf(out to proof.outbound,inc to proof.inbound,
        studyColumns(n,h.imageBasis+h.cycles) to proof.span)) {
        val status=verifyStudyReduction(m,r,remaining)
        if(status!=StudyProofStatus.VERIFIED) return status
        remaining-=r.steps.size
    }
    if(proof.outbound.rank!=h.outboundRank || proof.inbound.rank!=h.inboundRank ||
        proof.span.rank!=h.imageBasis.size+h.cycles.size ||
        proof.inbound.pivots.map { studyColumn(inc,it) }!=h.imageBasis) return StudyProofStatus.REJECTED
    // Check every original incoming column, not only selected basis columns.
    for(j in 0 until inc.columnCount) {
        val v=studyApply(out,studyColumn(inc,j)) ?: return StudyProofStatus.BOUNDED
        if(v.any { it!=Rational.ZERO }) return StudyProofStatus.REJECTED
    }
    for(cycle in h.cycles) {
        val v=studyApply(out,cycle) ?: return StudyProofStatus.BOUNDED
        if(v.any { it!=Rational.ZERO }) return StudyProofStatus.REJECTED
    }
    for((i,u) in proof.dualCycles.withIndex()) {
        for(v in h.imageBasis) {
            val pairing=dot(u,v) ?: return StudyProofStatus.BOUNDED
            if(pairing!=Rational.ZERO) return StudyProofStatus.REJECTED
        }
        for((j,v) in h.cycles.withIndex()) {
            val pairing=dot(u,v) ?: return StudyProofStatus.BOUNDED
            if(pairing!=(if(i==j) Rational.ONE else Rational.ZERO)) return StudyProofStatus.REJECTED
        }
    }
    return StudyProofStatus.VERIFIED
}
