#!/usr/bin/env bash
# Smoke-test every CopraRNA dependency. Run via: pixi run check-env
set -u
FAIL=0
CHECK_TIMEOUT=60   # seconds; any check taking longer is reported as hung

# stdin is closed for every check so no binary can block waiting for input,
# and a hard timeout turns a hang into a FAIL line instead of freezing the
# whole smoke test (timeout exit code 124 = killed by `timeout`).
check() {
    local desc="$1"; shift
    timeout "$CHECK_TIMEOUT" "$@" </dev/null >/dev/null 2>&1
    local rc=$?
    if [ "$rc" -eq 0 ]; then
        echo "  OK   $desc"
    elif [ "$rc" -eq 124 ]; then
        echo "  FAIL $desc  (hung: killed after ${CHECK_TIMEOUT}s timeout)"
        FAIL=1
    else
        echo "  FAIL $desc  (exit code $rc)"
        FAIL=1
    fi
}

echo "== Core binaries =="
check "IntaRNA"            IntaRNA --version
check "IntaRNA_1ui.pl"     test -x "$(command -v IntaRNA_1ui.pl)"
check "mafft"              mafft --version
check "clustalo"           clustalo --version
check "distmat (EMBOSS)"   distmat -help
# NOTE: fneighbor also writes "<datafile basename w/o leading dot>.treefile"
# into the CWD (independent of -outfile), so it must be cleaned up explicitly.
check "fneighbor (phylip)" bash -c "printf '3\n\na 0.0 0.1 0.2\nb 0.1 0.0 0.3\nc 0.2 0.3 0.0\n\n' > .fneighbor_smoke.dist && fneighbor -datafile .fneighbor_smoke.dist -outfile .fneighbor_smoke.out -treetype u > /dev/null 2>&1; rm -f .fneighbor_smoke.dist .fneighbor_smoke.out fneighbor_smoke.treefile"
check "domclust"           domclust -h
check "makeblastdb"        makeblastdb -version
check "blastp"             blastp -version
check "R"                  R --version
check "perl"               perl --version
check "python"             python --version
check "convert (IM)"       convert --version
check "zip"                zip --version
check "bzip2"              bzip2 --version
check "gawk"               gawk --version
check "sed"                sed --version
check "grep -P (PCRE)"     bash -c "echo x | grep -P 'x'"
check "sort -g"            bash -c "echo 1.5 | sort -g"

echo
echo "== Perl modules =="
for mod in Bio::SeqIO Bio::DB::EUtilities Getopt::Long List::MoreUtils Parallel::ForkManager Cwd; do
    check "perl -m$mod" perl -m"$mod" -e 1
done

echo
echo "== R packages =="
check "R: seqinr"            R --slave -e 'require(seqinr)'
check "R: RobustRankAggreg"  R --slave -e 'require(RobustRankAggreg)'
check "R: pheatmap"          R --slave -e 'require(pheatmap)'

echo
echo "== Python packages =="
check "python: numpy"      python -c 'import numpy'
check "python: matplotlib" python -c 'import matplotlib'
check "python: suds"       python -c 'import suds.client'

echo
if [ "$FAIL" -eq 0 ]; then
    echo "All dependency checks passed."
else
    echo "Some checks FAILED (see above)."
    exit 1
fi