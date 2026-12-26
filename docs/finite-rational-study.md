# Finite rational chain-complex study

This is an independent exact algebra workbench for small synthetic vector
spaces over the rationals. It does not compute a metric on a physical
manifold, use the numerical geometry engine, or infer integer torsion.
The initial module preserves zero-dimensional domains and codomains,
performs bounded reduced row echelon elimination with explicit elementary
row steps, and returns no partial rank when the step or coefficient bound
is exceeded. The native suite checks all 729 ternary 2-by-3 matrices against
an independent exhaustive minor criterion.

The chain study computes the quotient of the outgoing kernel by the incoming image, with explicit representatives and independent dual witnesses. The detached verifier replays invertible row operations rather than trusting the reducer; it verifies exact composition, rank, cycle membership, annihilation of boundaries, and dual pairings. It does not certify the producer's elapsed time or work counters.

## Offline certificate CLI

Use the existing pinned Kotlin/JDK build. A small input with a one-dimensional outgoing target and four-dimensional middle space is:

```text
CHAIN1
1 4
1 -1 0 0
4 1
1 1 1 0
```

```sh
./gradlew -q studyChain -PstudyCommand=certify < chain.txt > chain.proof
./gradlew -q studyChain -PstudyCommand=verify < chain.proof
```

An exact result is a versioned canonical detached text certificate. Verification reports `verified 2` for the example. Explicit bounds or invalid chains do not produce partial certificates. The hard fixture independently builds an invertible 24-dimensional rational basis change; exact composition, ranks 8 and 8, and quotient dimension 8 are verified. On Linux, package only the finite study with the pinned Gradle wrapper using `bash tools/package-finite-study.sh study.tar`. Extract into an empty directory; with the existing Kotlin/JDK23 toolchain and Gradle dependencies cached, run `./gradlew --offline test` and use the same CLI. `bash tools/verify-finite-study.sh` checks the exact manifest, runs the relocated native suite and actual CLI, and compares the repacked archive byte-for-byte. The original numerical runtime is excluded; existing Rational and Complex dependency sources are retained unmodified. Entry magnitudes are bounded to 4096 bits
and dimensions to 32.
