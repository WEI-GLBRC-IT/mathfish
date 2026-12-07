#!/bin/bash
# Run every TESTING.md CLI case. Prints outputVars for each so output can be
# diffed between backends. Intended to be invoked with:
#   docker exec -w /var/www/html mathfish bash /tests/run_cli_tests.sh
#
# (Mount this file in or copy it; we invoke from the host via docker exec.)

set -eo pipefail

ORG='AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG'
# 2-mismatch variant (positions 346-347 AC -> AA in probe binding region)
MM='AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTAAGGCAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG'

PROBE='GCTGCCTCCCGTAGGAGTCTGGAC'
COMPE='GCAGCCACACTGGAACTGAGACAC'

run_case() {
    local name="$1"; shift
    local script="$1"; shift
    local inputs="$1"; shift
    local CODE="t_${name}_$$"

    printf "%b" "$inputs" > "userFiles/inputVars_${CODE}.txt"
    python3 "$script" "$CODE" >/dev/null 2>&1 || { echo "[$name] SCRIPT FAILED"; return 1; }
    echo "### $name"
    cat "userFiles/outputVars_${CODE}.txt"
    echo
    # series/csv outputs if any
    for suffix in dg1series dg2series dg3series dgovseries facurve; do
        f="userFiles/${suffix}_${CODE}.csv"
        [ -f "$f" ] && { echo "--- $suffix ---"; cat "$f"; echo; }
    done
    rm -f userFiles/*${CODE}*
}

common_input="VAR_T\n46\nVAR_NA\n1\nVAR_organism\n${ORG}\n"

# 1. General Analysis
run_case general general.py \
"VAR_T\n46\nVAR_NA\n1\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${PROBE}\nVAR_targetmolecule\nssu\nVAR_domain\nb\nVAR_organism\n${ORG}\n"

# 2. dG1 Series
run_case dg1 dg1.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\n"
# 3. dG2 Series
run_case dg2 dg2.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\n"
# 4. dG3 Series
run_case dg3 dg3.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nssu\nVAR_domain\nb\n"
# 5. dGov Series
run_case dgov dgovser.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nssu\nVAR_domain\nb\n"

# 6. Formamide
run_case formamide formamide.py \
"VAR_T\n46\nVAR_NA\n1\nVAR_Po\n250\nVAR_targetmolecule\nssu\nVAR_domain\nb\nVAR_probes\n${PROBE}\nVAR_organisms\n${ORG}\n"

# 7. Mismatch
run_case mismatch mismatch.py \
"VAR_T\n46\nVAR_NA\n1\nVAR_Po\n250\nVAR_ipprobesequence\n${PROBE}\nVAR_targetmolecule\nssu\nVAR_domain\nb\nVAR_organism\n${ORG}\nVAR_mismatch\n${MM}\n"

# 8. Competitor
run_case competitor competitor.py \
"VAR_T\n46\nVAR_NA\n1\nVAR_Po\n250\nVAR_Co\n5000\nVAR_probe\n${PROBE}\nVAR_compe\n${COMPE}\nVAR_targetmolecule\nssu\nVAR_domain\nb\nVAR_organism\n${ORG}\nVAR_nontarget\n${ORG}\n"

# 9. General Analysis, partial eukaryote 28S target starting mid-domain (reference
# bases 1677-1936, inside domain 3: 1451-1878). Before 2026-11-19 newaligner built
# an empty fragment and deltaG3 crashed (user codes bKLlO, 1C24W).
# ref-elsu.txt has CRLF line ends: strip \r as well, or cut counts the CRs. Until
# 2026-12-03 this used tr -d '\n', and cases fed ref 1654-1909 with a 19-nt probe.
LSU_TGT=$(tr -d '\r\n' < inputFiles/ref-elsu.txt | cut -c1677-1936)
LSU_PROBE=$(printf '%s' "${LSU_TGT:19:20}" | rev | tr ACGT TGCA)
run_case general_lsu_partial general.py \
"VAR_T\n46\nVAR_NA\n0.9\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${LSU_PROBE}\nVAR_targetmolecule\nlsu\nVAR_domain\ne\nVAR_organism\n${LSU_TGT}\n"

# 10. General Analysis, partial 28S target that covers all of domain 3 (reference bases
# 1400-1950; domain 3 is 1451-1878). Probe at the same reference bases as case 9
# (1696-1715). The domain is whole, so no partial-domain warning (Safak, 2026-12-03).
LSU_TGT10=$(tr -d '\r\n' < inputFiles/ref-elsu.txt | cut -c1400-1950)
LSU_PROBE10=$(printf '%s' "${LSU_TGT10:296:20}" | rev | tr ACGT TGCA)
run_case general_lsu_whole_domain general.py \
"VAR_T\n46\nVAR_NA\n0.9\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${LSU_PROBE10}\nVAR_targetmolecule\nlsu\nVAR_domain\ne\nVAR_organism\n${LSU_TGT10}\n"

# 11. General Analysis, partial 28S target that cuts domain 3 at its 3' end (reference
# bases 1451-1800; 1801-1878 missing). Same probe bases as case 9. The old code never
# crashed on this shape; it computed dG3 on the cut domain silently. Expect the warning.
LSU_TGT11=$(tr -d '\r\n' < inputFiles/ref-elsu.txt | cut -c1451-1800)
LSU_PROBE11=$(printf '%s' "${LSU_TGT11:245:20}" | rev | tr ACGT TGCA)
run_case general_lsu_3prime_cut general.py \
"VAR_T\n46\nVAR_NA\n0.9\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${LSU_PROBE11}\nVAR_targetmolecule\nlsu\nVAR_domain\ne\nVAR_organism\n${LSU_TGT11}\n"

# 12-13. The 10% rule (Safak, 2026-12-04): warn only when more than round(10% of the
# domain's length) bases are missing. Domain 3 is 428 nt, so up to 43 may be missing.
# 12: reference bases 1400-1835, 43 of domain 3 missing (1836-1878): no warning.
# 13: reference bases 1400-1834, 44 missing: warning. Same probe bases as case 9.
LSU_TGT12=$(tr -d '\r\n' < inputFiles/ref-elsu.txt | cut -c1400-1835)
LSU_PROBE12=$(printf '%s' "${LSU_TGT12:296:20}" | rev | tr ACGT TGCA)
run_case general_lsu_within_tolerance general.py \
"VAR_T\n46\nVAR_NA\n0.9\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${LSU_PROBE12}\nVAR_targetmolecule\nlsu\nVAR_domain\ne\nVAR_organism\n${LSU_TGT12}\n"

LSU_TGT13=$(tr -d '\r\n' < inputFiles/ref-elsu.txt | cut -c1400-1834)
LSU_PROBE13=$(printf '%s' "${LSU_TGT13:296:20}" | rev | tr ACGT TGCA)
run_case general_lsu_over_tolerance general.py \
"VAR_T\n46\nVAR_NA\n0.9\nVAR_Po\n250\nVAR_entry\np\nVAR_ts1\nNA\nVAR_ts2\nNA\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\n${LSU_PROBE13}\nVAR_targetmolecule\nlsu\nVAR_domain\ne\nVAR_organism\n${LSU_TGT13}\n"

# 14-15. Series with target molecule = Other: the whole submitted sequence is folded. The
# expected values come from the code before 2026-12-06, which folded the unconstrained
# sequence again for every probe. dG3_series now folds it once per series, and no number
# may move. The browser sends no domain for Other (the field is disabled): PHP writes NA.
run_case dg3_other dg3.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nother\nVAR_domain\nNA\n"
run_case dgov_other dgovser.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nother\nVAR_domain\nNA\n"

# 16-17. Time limit (fold_time_budget_s in utils.py). MATHFISH_FOLD_BUDGET_S=0 uses the
# budget up before the first fold, so no probe is evaluated and the result is the ERROR
# message. Without the limit a long Other series ran past the load balancer's timeout and
# the user saw "504 Gateway Time-out" (Dan Noguera, 2026-12-06).
MATHFISH_FOLD_BUDGET_S=0 run_case dg3_time_limit dg3.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nother\nVAR_domain\nNA\n"
MATHFISH_FOLD_BUDGET_S=0 run_case dgov_time_limit dgovser.py "${common_input}VAR_ts1\n196\nVAR_ts2\n213\nVAR_pl\n15\nVAR_targetmolecule\nother\nVAR_domain\nNA\n"

# 18. More probes than a series allows (21, the maximum is 20). Until 2026-12-06 dg3.py
# crashed here (NameError on DG3) and the page said "Error encountered" in place of the
# "maximum number allowed" message.
run_case dg3_too_many dg3.py "${common_input}VAR_ts1\n196\nVAR_ts2\n230\nVAR_pl\n15\nVAR_targetmolecule\nssu\nVAR_domain\nb\n"

# 19. General Analysis, LSU sequence with SSU selected (the E. coli 23S reference as
# target, site 500-520). The SSU reference's domain 1 aligns after position 500, so no
# domain started at or before the site: "max() arg is an empty sequence". Broken by the
# 2026-11-19 fix, found by Safak 2026-12-06 (code g1y7z). Expect the bad-alignment warning.
WRONG_MOL=$(tr -d '\r\n' < inputFiles/ref-blsu.txt)
run_case general_lsu_as_ssu general.py \
"VAR_T\n46\nVAR_NA\n1\nVAR_Po\n250\nVAR_entry\nt\nVAR_ts1\n500\nVAR_ts2\n520\nVAR_iptargetsequence\nNA\nVAR_ipprobesequence\nNA\nVAR_targetmolecule\nssu\nVAR_domain\nb\nVAR_organism\n${WRONG_MOL}\n"
