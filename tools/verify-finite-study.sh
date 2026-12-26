#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
stage="$(mktemp -d)"
trap 'rm -rf "$stage"' EXIT
mkdir "$stage/relocated"
bash "$root/tools/package-finite-study.sh" "$stage/one.tar"
bash "$root/tools/package-finite-study.sh" "$stage/two.tar"
cmp "$stage/one.tar" "$stage/two.tar"
tar -xf "$stage/one.tar" -C "$stage/relocated"
(
  cd "$stage/relocated"
  sha256sum -c SOURCE-MANIFEST.sha256
  ./gradlew --no-daemon --offline test
  printf '%s\n' 'CHAIN1 1 4 1 -1 0 0 4 1 1 1 1 0' > "$stage/input.txt"
  ./gradlew --no-daemon --offline -q studyChain -PstudyCommand=certify < "$stage/input.txt" > "$stage/proof.txt"
  ./gradlew --no-daemon --offline -q studyChain -PstudyCommand=verify < "$stage/proof.txt" > "$stage/result.txt"
  grep -Fx 'verified 2' "$stage/result.txt"
  bash tools/package-finite-study.sh "$stage/repack.tar"
)
cmp "$stage/one.tar" "$stage/repack.tar"
mkdir -p "$root/build/finite-study"
cp "$stage/one.tar" "$root/build/finite-study/finite-chain-study.tar"
(
  cd "$root/build/finite-study"
  sha256sum finite-chain-study.tar > finite-chain-study.tar.sha256
)
echo "FINITE-STUDY-RELOCATED verified 2 and byte-identical repack"
