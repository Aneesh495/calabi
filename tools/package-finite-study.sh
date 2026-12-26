#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
root="$(cd "$(dirname "$0")/.." && pwd)"
[[ $# -eq 1 ]] || { echo "usage: bash tools/package-finite-study.sh OUTPUT.tar" >&2; exit 1; }
out="$(realpath -m "$1")"
[[ ! -e "$out" ]] || { echo "output already exists" >&2; exit 1; }
stage="$(mktemp -d)"
trap 'rm -rf "$stage"' EXIT
files=(
  LICENSE
  docs/finite-rational-study.md
  gradlew
  gradle/wrapper/gradle-wrapper.jar
  gradle/wrapper/gradle-wrapper.properties
  study/finite-chain/build.gradle.kts
  study/finite-chain/settings.gradle.kts
  tools/package-finite-study.sh
  tools/verify-finite-study.sh
  src/main/kotlin/calabi/algebra/Complex.kt
  src/main/kotlin/calabi/algebra/Rational.kt
  src/main/kotlin/calabi/algebra/StudyMatrix.kt
  src/main/kotlin/calabi/algebra/StudyChain.kt
  src/main/kotlin/calabi/algebra/StudyChainProof.kt
  src/main/kotlin/calabi/algebra/StudyChainCodec.kt
  src/test/kotlin/calabi/algebra/StudyMatrixTest.kt
  src/test/kotlin/calabi/algebra/StudyChainTest.kt
  src/test/kotlin/calabi/algebra/StudyChainProofTest.kt
  src/test/kotlin/calabi/algebra/StudyChainCodecTest.kt
  src/test/kotlin/calabi/algebra/StudyChainHardTest.kt
)
for f in "${files[@]}"; do
  install -D -m 0644 "$root/$f" "$stage/$f"
done
chmod 0755 "$stage/gradlew"
install -m 0644 "$stage/study/finite-chain/build.gradle.kts" "$stage/build.gradle.kts"
install -m 0644 "$stage/study/finite-chain/settings.gradle.kts" "$stage/settings.gradle.kts"
(
  cd "$stage"
  find . -type f ! -name SOURCE-MANIFEST.sha256 -printf '%P\n' | sort | while IFS= read -r f; do sha256sum "$f"; done > SOURCE-MANIFEST.sha256
  chmod 0644 SOURCE-MANIFEST.sha256
  mapfile -t entries < <(find . -type f -printf '%P\n' | sort)
  tar --format=ustar --mtime=@0 --owner=0 --group=0 --numeric-owner --no-recursion -cf "$out" "${entries[@]}"
)
printf '%s\n' "FINITE-STUDY-PACKAGE $(stat -c %s "$out") bytes $(sha256sum "$out" | cut -d' ' -f1)"
