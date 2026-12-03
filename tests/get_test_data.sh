#!/usr/bin/env bash
# Downloads public ABIF trace and panel/bin reference files used by the tests and screenshot generator.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data
tmp="$(mktemp -d)"
git clone -q --depth 1 https://github.com/cran/seqinr.git "$tmp/seqinr"
cp "$tmp"/seqinr/inst/abif/*.fsa "$tmp"/seqinr/inst/abif/*.txt data/
curl -sSL -o data/test.fsa https://raw.githubusercontent.com/biopython/biopython/master/Tests/Abi/test.fsa
rm -rf "$tmp"
echo "Test data downloaded to tests/data/"
