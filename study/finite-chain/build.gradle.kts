plugins {
    kotlin("jvm") version "2.1.10"
    application
}
repositories { mavenCentral() }
dependencies {
    testImplementation(kotlin("test"))
    testImplementation("org.junit.jupiter:junit-jupiter:5.11.4")
}
tasks.test {
    useJUnitPlatform()
    testLogging { events("passed","skipped","failed"); showStandardStreams = true }
}
kotlin { jvmToolchain(23) }
application { mainClass.set("calabi.algebra.StudyChainCodecKt") }
tasks.register<JavaExec>("studyChain") {
    classpath = sourceSets.main.get().runtimeClasspath
    mainClass.set("calabi.algebra.StudyChainCodecKt")
    standardInput = System.`in`
    args = (findProperty("studyCommand") as? String)?.let { listOf(it) } ?: emptyList()
}
