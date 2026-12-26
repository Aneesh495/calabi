plugins {
    kotlin("jvm") version "2.1.10"
    application
}

group = "io.github.aneesh495.calabi"
version = "1.0.0"

repositories {
    mavenCentral()
}

dependencies {
    implementation("org.jetbrains.kotlinx:kotlinx-coroutines-core:1.10.1")
    testImplementation(kotlin("test"))
    testImplementation("org.junit.jupiter:junit-jupiter:5.11.4")
}

sourceSets {
    main {
        kotlin.srcDirs("src/main/kotlin", "bench/src/main/kotlin")
    }
}

application {
    mainClass.set("calabi.MainKt")
}

tasks.test {
    useJUnitPlatform()
    testLogging {
        events("passed", "skipped", "failed")
    }
}

kotlin {
    jvmToolchain(23)
}

// Offline mathematical study entry point; existing application unchanged.
tasks.register<JavaExec>("studyChain") {
    classpath = sourceSets.main.get().runtimeClasspath
    mainClass.set("calabi.algebra.StudyChainCodecKt")
    standardInput = System.`in`
    args = (findProperty("studyCommand") as? String)?.let { listOf(it) } ?: emptyList()
}
