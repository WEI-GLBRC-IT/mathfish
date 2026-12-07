#!/bin/bash
# POST every analysis form through Apache + PHP, using the same inputs as
# run_cli_tests.sh (which calls the Python scripts directly and so never
# exercises PHP). Intended to be invoked with:
#   docker cp tests/run_http_tests.sh mathfish:/tmp/run_http_tests.sh
#   docker exec mathfish bash /tmp/run_http_tests.sh
#
# A page passes when it returns HTTP 200, shows no error text, and every plot
# it links to downloads as a PNG. PHP warnings go to the Apache error log, not
# the page, so also check `docker logs` (CI does).

set -o pipefail

BASE="${BASE:-http://localhost}"

ORG='AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG'
# 2-mismatch variant (positions 346-347 AC -> AA in probe binding region)
MM='AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTAAGGCAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG'

PROBE='GCTGCCTCCCGTAGGAGTCTGGAC'
COMPE='GCAGCCACACTGGAACTGAGACAC'

checked=0
passed=0

# check_page <name> <page.php> <curl --data-urlencode args...> [--expect-alignments N]
# --expect-alignments N: the page must show exactly N "PROBE ALIGNMENT WITH TARGET ORGANISM" blocks.
check_page() {
    local name="$1"; shift
    local page="$1"; shift
    local body code fail="" plots=0 src got want="" n
    local args=()
    while [ $# -gt 0 ]; do
        if [ "$1" = --expect-alignments ]; then want="$2"; shift 2; else args+=("$1"); shift; fi
    done
    checked=$((checked + 1))
    body=$(mktemp)

    code=$(curl -sS -o "$body" -w '%{http_code}' "${args[@]}" "$BASE/$page") || fail="curl failed"
    if [ -n "$want" ]; then
        # grep -o | wc -l, not grep -c: the page prints every block on ONE line.
        n=$(grep -o 'PROBE ALIGNMENT WITH TARGET ORGANISM' "$body" | wc -l | tr -d ' ')
        [ "$n" = "$want" ] || fail="${fail:+$fail; }$n alignment block(s), expected $want"
    fi
    [ "$code" = 200 ] || fail="${fail:+$fail; }HTTP $code"
    if grep -qE 'Error encountered|Long sequence error|Image not found|<b>(Warning|Fatal error|Deprecated|Notice)</b>' "$body"; then
        fail="${fail:+$fail; }error text in page: $(grep -oE 'Error encountered|Long sequence error|Image not found|<b>(Warning|Fatal error|Deprecated|Notice)</b>' "$body" | head -1)"
    fi
    for src in $(grep -oE 'src="userFiles/[A-Za-z0-9_]+\.png"' "$body" | cut -d'"' -f2); do
        plots=$((plots + 1))
        got=$(curl -sS -o /dev/null -w '%{http_code} %{content_type}' "$BASE/$src")
        [ "$got" = "200 image/png" ] || fail="${fail:+$fail; }$src -> $got"
    done
    [ "$plots" -gt 0 ] || fail="${fail:+$fail; }no plot linked"
    rm -f "$body"

    if [ -z "$fail" ]; then
        passed=$((passed + 1))
        echo "[$name] OK ($page, $plots plot(s))"
    else
        echo "[$name] FAIL ($page): $fail"
    fi
}

# check_refused <name> <page.php> <curl --data-urlencode args...>
# The page must answer HTTP 200 with the "Input error!!" message from inputchecks.php, run nothing
# (no "Error encountered", no plot), and echo nothing unescaped.
check_refused() {
    local name="$1"; shift
    local page="$1"; shift
    local body code fail=""
    refused_checked=$((refused_checked + 1))
    body=$(mktemp)
    code=$(curl -sS -o "$body" -w '%{http_code}' "$@" "$BASE/$page") || fail="curl failed"
    [ "$code" = 200 ] || fail="${fail:+$fail; }HTTP $code"
    grep -q 'Input error!!' "$body" || fail="${fail:+$fail; }no 'Input error!!' message"
    grep -qE 'Error encountered|src="userFiles/|<script>alert' "$body" && fail="${fail:+$fail; }the page ran or echoed input"
    if [ -z "$fail" ]; then
        refused_passed=$((refused_passed + 1))
        echo "[$name] REFUSED OK ($page): $(grep -o 'Input error!![^.]*' "$body" | head -1)"
    else
        echo "[$name] FAIL ($page): $fail"
    fi
    rm -f "$body"
}
refused_checked=0
refused_passed=0

common=(--data-urlencode T=46 --data-urlencode NA=1)
target=(--data-urlencode targetmolecule=ssu --data-urlencode domain=b)
series=(--data-urlencode "organism=$ORG" --data-urlencode ts1=196 --data-urlencode ts2=213 --data-urlencode pl=15)

check_page general Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=p \
    --data-urlencode "ipprobesequence=$PROBE" --data-urlencode "organism=$ORG"
check_page dg1 dg1.php "${common[@]}" "${series[@]}"
check_page dg2 dg2.php "${common[@]}" "${series[@]}"
check_page dg3 dg3.php "${common[@]}" "${series[@]}" "${target[@]}"
# Target molecule = Other folds the whole submitted sequence; the browser sends no domain.
check_page dg3-other dg3.php "${common[@]}" "${series[@]}" --data-urlencode targetmolecule=other
check_page dgov dgovser.php "${common[@]}" "${series[@]}" "${target[@]}"
check_page formamide formamide.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "probe[]=$PROBE" --data-urlencode "organism[]=$ORG" --data-urlencode chkdata=0
# Repeated and out-of-range rows must collapse to one pair (SYS-4247). Before the fix this ran
# 6 full passes and then failed with "Error encountered"; now it is one normal result.
check_page formamide-repeats formamide.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "probe[]=$PROBE" --data-urlencode "organism[]=$ORG" \
    --data-urlencode "chkdata=0 0 0 0 0 0 0 0 9 -1 x 00" \
    --expect-alignments 1
# What the browser sends when row 1 is unchecked: only the checked rows' probe[]/organism[]
# (unchecked rows are disabled), and chkdata names the rows. Each checked row must give a pair.
check_page formamide-rows-2-4 formamide.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "probe[]=$PROBE" --data-urlencode "organism[]=$ORG" \
    --data-urlencode "probe[]=$COMPE" --data-urlencode "organism[]=$ORG" \
    --data-urlencode "chkdata= 1 3" \
    --expect-alignments 2
check_page formamide-row-3 formamide.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "probe[]=$PROBE" --data-urlencode "organism[]=$ORG" \
    --data-urlencode "chkdata= 2" \
    --expect-alignments 1
check_page mismatch Step3.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "ipprobesequence=$PROBE" --data-urlencode "organism=$ORG" --data-urlencode "mismatch=$MM"
check_page competitor compe.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode Co=5000 \
    --data-urlencode "probe=$PROBE" --data-urlencode "compe=$COMPE" \
    --data-urlencode "organism=$ORG" --data-urlencode "nontarget=$ORG"

# General Analysis by target-site positions and by target-site sequence (the probe's site is 332-355),
# and a lower-case probe: the server checks must accept all three (inputchecks.php).
check_page general-positions Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=t \
    --data-urlencode ts1=332 --data-urlencode ts2=355 --data-urlencode "organism=$ORG"
check_page general-site-sequence Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=s \
    --data-urlencode "iptargetsequence=${ORG:331:24}" --data-urlencode "organism=$ORG"
check_page general-lowercase Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=p \
    --data-urlencode "ipprobesequence=$(echo "$PROBE" | tr 'ACGT' 'acgt')" --data-urlencode "organism=$ORG"

# Requests sent without the form: inputchecks.php refuses them before any Python runs
# (Safak, 2026-12-06, item 6b; production log/ 12-04..12-07 held int('NA'), NoneType and KeyError tracebacks).
ORG_N="${ORG:0:199}N${ORG:200}"
check_refused no-NA dg3.php --data-urlencode T=46 "${series[@]}" "${target[@]}"
check_refused ts1-not-number dg1.php --data-urlencode T=46 --data-urlencode NA=1 --data-urlencode "organism=$ORG" \
    --data-urlencode ts1=NA --data-urlencode ts2=213 --data-urlencode pl=15
check_refused site-has-N dg3.php "${common[@]}" "${target[@]}" --data-urlencode "organism=$ORG_N" \
    --data-urlencode ts1=196 --data-urlencode ts2=213 --data-urlencode pl=15
check_refused site-past-end dgovser.php "${common[@]}" "${target[@]}" --data-urlencode "organism=$ORG" \
    --data-urlencode ts1=750 --data-urlencode ts2=770 --data-urlencode pl=15
check_refused probe-not-iupac Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=p \
    --data-urlencode "ipprobesequence=<script>alert(1)</script>" --data-urlencode "organism=$ORG"
check_refused entry-unknown Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=q \
    --data-urlencode "ipprobesequence=$PROBE" --data-urlencode "organism=$ORG"
check_refused molecule-unknown dg3.php "${common[@]}" "${series[@]}" --data-urlencode targetmolecule=xyz --data-urlencode domain=b
check_refused domain-path dg3.php "${common[@]}" "${series[@]}" --data-urlencode targetmolecule=ssu --data-urlencode domain=../b
check_refused formamide-probe-digits formamide.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "probe[]=GCTG1234" --data-urlencode "organism[]=$ORG" --data-urlencode chkdata=0
check_refused competitor-Co-text compe.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode Co=abc \
    --data-urlencode "probe=$PROBE" --data-urlencode "compe=$COMPE" \
    --data-urlencode "organism=$ORG" --data-urlencode "nontarget=$ORG"
check_refused na-out-of-range dg2.php --data-urlencode T=46 --data-urlencode NA=5 "${series[@]}"
check_refused general-site-reversed Step2.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 --data-urlencode entry=t \
    --data-urlencode ts1=355 --data-urlencode ts2=332 --data-urlencode "organism=$ORG"
check_refused mismatch-no-probe Step3.php "${common[@]}" "${target[@]}" --data-urlencode Po=250 \
    --data-urlencode "organism=$ORG" --data-urlencode "mismatch=$MM"

echo "pages checked: $checked, passed: $passed"
echo "refusals checked: $refused_checked, passed: $refused_passed"
[ "$checked" -eq 15 ] && [ "$passed" -eq 15 ] && [ "$refused_checked" -eq 13 ] && [ "$refused_passed" -eq 13 ]
