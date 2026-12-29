#!/bin/sh
# Build Pilon 1.24 with the fixes from upstream_fixes.patch, for the comparison scripts.
# Needs git, curl and a JDK. Usage: tests/build_oracle.sh WORK_DIRECTORY
set -eu
tests=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
cd "$1"
scala=2.13.18
[ -f pilon-1.24.jar ] ||
    curl -sSfLO https://github.com/broadinstitute/pilon/releases/download/v1.24/pilon-1.24.jar
for part in compiler library reflect; do
    [ -f "scala-$part-$scala.jar" ] ||
        curl -sSfLO "https://repo1.maven.org/maven2/org/scala-lang/scala-$part/$scala/scala-$part-$scala.jar"
done
[ -d pilon ] || git clone -q https://github.com/broadinstitute/pilon.git
build=$(mktemp -d "$PWD/build.XXXXXX")
git -C pilon archive 3d36fdca76d200a2dacf1114c8ce1a0ae5a30911 | tar -x -C "$build"
(cd "$build" && git init -q && git apply "$tests/upstream_fixes.patch")
mkdir "$build/classes"
find "$build/src/main/scala" -name '*.scala' > "$build/sources"
java -cp "scala-compiler-$scala.jar:scala-library-$scala.jar:scala-reflect-$scala.jar" \
    scala.tools.nsc.Main -nowarn -classpath pilon-1.24.jar -d "$build/classes" "@$build/sources"
cp pilon-1.24.jar pilon-1.24-fixed.jar
jar uf pilon-1.24-fixed.jar -C "$build/classes" .
echo "$PWD/pilon-1.24-fixed.jar"
