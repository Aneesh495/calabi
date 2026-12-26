package calabi.algebra

import java.math.BigInteger

data class StudyChainInput(val outbound: StudyMatrix, val inbound: StudyMatrix)
data class StudyChainBundle(val input: StudyChainInput, val proof: StudyChainProof)

private const val STUDY_TEXT_LIMIT = 2_000_000

/** Strict canonical whitespace-separated rational certificate, versioned.
 * Text is bounded before allocation; dimensions and list sizes are validated
 * before reading their elements. Rational tokens must be reduced.
 */
private class StudyReader(text: String) {
    private val tokens: List<String>
    private var index=0
    init {
        require(text.length in 1..STUDY_TEXT_LIMIT)
        tokens=text.trim().split(Regex("\\s+"))
        require(tokens.size<=200_000)
    }
    fun token():String {
        require(index<tokens.size) { "truncated finite study" }
        return tokens[index++]
    }
    fun number(max:Int):Int {
        val s=token()
        val n=s.toIntOrNull()
        require(n!=null && n in 0..max && s==n.toString())
        return n
    }
    fun rational():Rational {
        val s=token()
        require(s.length<=2500 && s.matches(Regex("-?[0-9]+(/[0-9]+)?")))
        val parts=s.split('/')
        val value=Rational.of(BigInteger(parts[0]),if(parts.size==2) BigInteger(parts[1]) else BigInteger.ONE)
        require(StudyMatrix.bounded(value) && s==value.toString())
        return value
    }
    fun matrix():StudyMatrix {
        val r=number(32)
        val c=number(32)
        return StudyMatrix(r,c,List(r){List(c){rational()}})
    }
    fun vectors(n:Int):List<List<Rational>> = List(number(32)){List(n){rational()}}
    fun reduction():StudyReduction {
        val reduced=matrix()
        val pivots=List(number(32)){number(31)}
        val steps=List(number(4096)) {
            when(token()) {
                "S" -> StudyRowStep.Swap(number(31),number(31))
                "M" -> StudyRowStep.Scale(number(31),rational())
                "A" -> StudyRowStep.Add(number(31),number(31),rational())
                else -> throw IllegalArgumentException("unknown elementary operation")
            }
        }
        return StudyReduction(reduced,pivots,steps)
    }
    fun finish() { require(index==tokens.size) { "trailing finite study data" } }
}

private fun StringBuilder.line(values:Iterable<Any>) {
    append(values.joinToString(" ")).append('\n')
}
private fun StringBuilder.matrix(m:StudyMatrix) {
    line(listOf(m.rowCount,m.columnCount))
    for(row in m.rows) if(row.isNotEmpty()) line(row)
}
private fun StringBuilder.vectors(vectors:List<List<Rational>>) {
    line(listOf(vectors.size))
    for(v in vectors) if(v.isNotEmpty()) line(v)
}
private fun StringBuilder.reduction(r:StudyReduction) {
    matrix(r.reduced)
    line(listOf(r.pivots.size)+r.pivots)
    line(listOf(r.steps.size))
    for(step in r.steps) when(step) {
        is StudyRowStep.Swap -> line(listOf("S",step.first,step.second))
        is StudyRowStep.Scale -> line(listOf("M",step.row,step.factor))
        is StudyRowStep.Add -> line(listOf("A",step.target,step.source,step.factor))
    }
}

fun encodeStudyInput(input:StudyChainInput):String=buildString {
    append("CHAIN1\n")
    matrix(input.outbound);matrix(input.inbound)
}
fun decodeStudyInput(text:String):StudyChainInput {
    val r=StudyReader(text)
    require(r.token()=="CHAIN1")
    val result=StudyChainInput(r.matrix(),r.matrix())
    require(result.outbound.columnCount==result.inbound.rowCount)
    r.finish()
    return result
}

fun encodeStudyBundle(bundle:StudyChainBundle):String=buildString {
    append("CHAIN-PROOF1\n")
    matrix(bundle.input.outbound);matrix(bundle.input.inbound)
    val p=bundle.proof
    val h=p.homology
    line(listOf(h.middleDimension,h.outboundRank,h.inboundRank,h.stepsUsed))
    vectors(h.imageBasis);vectors(h.cycles)
    reduction(p.outbound);reduction(p.inbound);reduction(p.span)
    vectors(p.dualCycles)
}
fun decodeStudyBundle(text:String):StudyChainBundle {
    val r=StudyReader(text)
    require(r.token()=="CHAIN-PROOF1")
    val input=StudyChainInput(r.matrix(),r.matrix())
    require(input.outbound.columnCount==input.inbound.rowCount)
    val n=r.number(32)
    require(n==input.outbound.columnCount)
    val outRank=r.number(n);val incRank=r.number(n);val stepsUsed=r.number(4096)
    val images=r.vectors(n);val cycles=r.vectors(n)
    val out=r.reduction();val inc=r.reduction();val span=r.reduction()
    val dual=r.vectors(n)
    r.finish()
    return StudyChainBundle(input,StudyChainProof(StudyHomology(n,outRank,incRank,images,cycles,stepsUsed),out,inc,span,dual))
}

/** Offline CLI result. Exit 0 certified/verified, 1 invalid/rejected, 2 bounded.
 * The input and certificate describe mathematical objects only.
 */
fun studyChainCommand(command:String,text:String):Pair<Int,String> = try {
    when(command) {
        "certify" -> {
            val input=decodeStudyInput(text)
            val initial=finiteChainHomology(input.outbound,input.inbound)
            when(initial) {
                is StudyChainResult.NotChain -> 1 to "not-chain ${initial.targetRow} ${initial.sourceColumn} ${initial.entry}\n"
                StudyChainResult.Bounded -> 2 to "bounded\n"
                is StudyChainResult.Exact -> {
                    val proof=certifyStudyChain(input.outbound,input.inbound)
                    if(proof==null) 2 to "bounded\n"
                    else {
                        val encoded=encodeStudyBundle(StudyChainBundle(input,proof))
                        if(encoded.length>STUDY_TEXT_LIMIT) 2 to "bounded\n" else 0 to encoded
                    }
                }
            }
        }
        "verify" -> {
            val bundle=decodeStudyBundle(text)
            when(verifyStudyChain(bundle.input.outbound,bundle.input.inbound,bundle.proof)) {
                StudyProofStatus.VERIFIED -> 0 to "verified ${bundle.proof.homology.dimension}\n"
                StudyProofStatus.BOUNDED -> 2 to "bounded\n"
                StudyProofStatus.REJECTED -> 1 to "rejected\n"
            }
        }
        else -> 1 to "usage: studyChain certify|verify\n"
    }
} catch(_: IllegalArgumentException) { 1 to "invalid\n" }

fun main(args:Array<String>) {
    if(args.size!=1) {
        print("usage: studyChain certify|verify\n")
        kotlin.system.exitProcess(1)
    }
    val input=StringBuilder()
    val reader=System.`in`.bufferedReader(Charsets.UTF_8)
    val buffer=CharArray(4096)
    while(true) {
        val count=reader.read(buffer)
        if(count<0)break
        if(input.length+count>STUDY_TEXT_LIMIT) {
            print("bounded\n");kotlin.system.exitProcess(2)
        }
        input.append(buffer,0,count)
    }
    val (status,output)=studyChainCommand(args[0],input.toString())
    print(output)
    if(status!=0)kotlin.system.exitProcess(status)
}
