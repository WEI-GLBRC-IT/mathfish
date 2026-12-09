# Site Functionality Testing

This document describes how to validate a running mathFISH container. Each of the eight analysis features has a CLI test (driven by `general.py`, `dg1.py`, etc. inside the container) and a Web UI procedure for manual checks. Expected output values are listed for each so a successful run is unambiguous.

## Running the full CLI suite

`tests/run_cli_tests.sh` runs 19 CLI cases in sequence (the 8 features below; cases 9-13: General Analysis on partial eukaryote 28S targets; cases 14-18: series with target molecule = Other, the series time limit, and the over-20-probes message; case 19: an LSU sequence with SSU selected. Case 9 is the 2026-11-19 crash and cuts domain 3 at its 5' end; case 10 covers domain 3 whole and must show no partial-domain warning; case 11 cuts domain 3 at its 3' end; cases 12 and 13 sit either side of the 10% rule (43 and 44 of domain 3's 428 nt missing: no warning, then a warning). Cases 14 and 15 are the ΔG°3 and ΔG°overall series with target molecule = Other, with expected values from the code that folded the unconstrained sequence once per probe; cases 16 and 17 set `MATHFISH_FOLD_BUDGET_S=0` and expect the time-limit ERROR message; case 18 asks for 21 probes and expects the "maximum number allowed is 20" message; case 19 runs General Analysis on the E. coli 23S reference with SSU selected and expects the bad-alignment warning (it crashed from 2026-11-19 to 2026-12-06, code g1y7z). See `internal/docs/`) and prints one block per case. Useful for quick regression checks after changing the image or the Python code.

```bash
docker cp tests/run_cli_tests.sh mathfish:/tmp/run_cli_tests.sh
docker exec -w /var/www/html mathfish bash /tmp/run_cli_tests.sh > tests.out
python3 tests/compare_cli_output.py tests/expected_cli.out tests.out
```

`compare_cli_output.py` checks the run against `expected_cli.out`, the output of the last PHP 7.4 / numpy 1.19 image. Text must match exactly; numbers must match to 1e-9 relative, which absorbs last-digit drift between numpy builds. It prints how many numbers it compared, and exits non-zero on any mismatch or on empty output. CI runs it on every build.

## Posting the forms through Apache + PHP

The CLI suite calls the Python scripts directly, so it never exercises PHP. `tests/run_http_tests.sh` posts each of the 8 forms with the same inputs, plus a ΔG°3 series with target molecule = Other and three formamide posts: repeated and out-of-range rows must return one result (SYS-4247), and rows 2+4 or row 3 alone, sent the way the browser sends them, must return one result per checked row. It also posts General Analysis by target-site positions, by target-site sequence and with a lower-case probe, and 13 requests a browser form would not send (a missing or non-numeric field, a non-IUPAC probe, an N inside a series target site, an unknown choice): each must get the `Input error!!` message from `web/inputchecks.php` and run nothing (`internal/docs/2026-12-07_server-input-checks.md`). A page passes on HTTP 200, no error text, and every linked plot downloading as a PNG. PHP warnings go to the Apache error log rather than the page, so check that too:

```bash
docker cp tests/run_http_tests.sh mathfish:/tmp/run_http_tests.sh
docker exec mathfish bash /tmp/run_http_tests.sh          # expect "pages checked: 15, passed: 15" and "refusals checked: 13, passed: 13"
docker logs mathfish 2>&1 | grep -cE 'PHP (Parse error|Fatal error|Warning|Deprecated|Notice)'   # expect 0
```

## Benchmark: 190 cases

`tests/benchmark/` runs 190 cases built from the reference files: probes in the middle of every domain, across every
domain boundary and at both ends of all 6 references; the three ways of giving a probe site; partial sequences cut at
either end, inside one domain, or across one boundary; wrong molecule or domain labels; mismatch, competitor,
formamide (1-5 rows) and series runs; and runs at 37 °C and at 0.5 M Na+. `cases.py` writes the list (no randomness),
`run_matrix.py` runs it in a code tree and prints one `### <name>` block per case, and CI compares the result with
`expected_matrix.out` using `compare_cli_output.py` (same rules as the CLI suite).

```bash
docker cp tests/benchmark mathfish:/tmp/benchmark
docker exec mathfish sh -c 'python3 /tmp/benchmark/cases.py /var/www/html/inputFiles > /tmp/cases.json'   # "cases: 190 ..."
docker exec -e MATRIX_JOBS=4 mathfish python3 /tmp/benchmark/run_matrix.py /var/www/html /tmp/cases.json > matrix.out   # 4 at once; times on stderr
python3 tests/compare_cli_output.py tests/benchmark/expected_matrix.out matrix.out
```

`compare_trees.py` compares two code trees case by case (used on 2026-12-08 to compare the current code with the
code before 2026-11-19; results in `internal/docs/2026-12-08_old-vs-new-benchmark.md`). When a change is meant to move
numbers, run it against the previous commit's tree, check every difference it lists, and only then replace
`expected_matrix.out`.

## Feature Tests

All features can be tested via the web UI or via CLI commands inside the Docker container. The CLI tests below use a sample E. coli 16S rRNA sequence and the EUB338 probe.

### Test Data

**E. coli 16S rRNA sequence** (used in all tests):
```
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
```

**EUB338 probe** (universal bacterial probe, perfect match):
```
GCTGCCTCCCGTAGGAGTCTGGAC
```

---

### 1. General Analysis

**Web UI Test:**
1. Navigate to General Analysis page
2. Select "Probe Sequence Entry" and enter the EUB338 probe
3. Select "Small Subunit rRNA" and "Bacteria"
4. Paste the E. coli 16S sequence
5. Submit and verify results show ΔG values and plots

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_general_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_Po
250
VAR_entry
p
VAR_ts1
NA
VAR_ts2
NA
VAR_iptargetsequence
NA
VAR_ipprobesequence
GCTGCCTCCCGTAGGAGTCTGGAC
VAR_targetmolecule
ssu
VAR_domain
b
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
EOF
python3 general.py "$CODE"
echo "=== Results ==="
cat userFiles/outputVars_${CODE}.txt
rm -f userFiles/*${CODE}*
'
```

**Expected:** Output file with ΔG₁≈-32.6, ΔG₂≈-1.6, ΔG₃≈-15.1, ΔGov≈-15.8, HE≈0.9999

---

### 2. ΔG₁ Series

**Web UI Test:**
1. Navigate to **ΔG°₁ Series** page (deltaG1.html)
2. Set Temperature: `46`, [Na+]: `1`
3. Enter target frame: 5' end: `196`, 3' end: `213`, Probe Length: `15`
4. Paste the E. coli 16S sequence in the organism field
5. Submit and verify a plot and CSV download appear

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_dg1_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_ts1
196
VAR_ts2
213
VAR_pl
15
EOF
python3 dg1.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
cat userFiles/dg1series_${CODE}.csv
rm -f userFiles/*${CODE}*
'
```

**Expected:** CSV with 4 probes, ΔG₁ values ranging from -18 to -22 kcal/mol

---

### 3. ΔG₂ Series

**Web UI Test:**
1. Navigate to **ΔG°₂ Series** page (deltaG2.html)
2. Set Temperature: `46`, [Na+]: `1`
3. Enter target frame: 5' end: `196`, 3' end: `213`, Probe Length: `15`
4. Paste the E. coli 16S sequence in the organism field
5. Submit and verify a plot and CSV download appear

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_dg2_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_ts1
196
VAR_ts2
213
VAR_pl
15
EOF
python3 dg2.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
cat userFiles/dg2series_${CODE}.csv
rm -f userFiles/*${CODE}*
'
```

**Expected:** CSV with 4 probes, ΔG₂ values around -0.2 to -0.6 kcal/mol

---

### 4. ΔG₃ Series

**Web UI Test:**
1. Navigate to **ΔG°₃ Series** page (deltaG3.html)
2. Set Temperature: `46`, [Na+]: `1`
3. Enter target frame: 5' end: `196`, 3' end: `213`, Probe Length: `15`
4. Select Target Molecule: **Small Subunit rRNA**, Domain: **Bacteria**
5. Paste the E. coli 16S sequence in the organism field
6. Submit and verify a plot and CSV download appear

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_dg3_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_ts1
196
VAR_ts2
213
VAR_pl
15
VAR_targetmolecule
ssu
VAR_domain
b
EOF
python3 dg3.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
cat userFiles/dg3series_${CODE}.csv
rm -f userFiles/*${CODE}*
'
```

**Expected:** CSV with 4 probes, ΔG₃ values around -2.8 to -7.8 kcal/mol

---

### 5. ΔGoverall Series

**Web UI Test:**
1. Navigate to **ΔG°overall Series** page (dgovseries.html)
2. Set Temperature: `46`, [Na+]: `1`
3. Enter target frame: 5' end: `196`, 3' end: `213`, Probe Length: `15`
4. Select Target Molecule: **Small Subunit rRNA**, Domain: **Bacteria**
5. Paste the E. coli 16S sequence in the organism field
6. Submit and verify a plot and CSV download appear

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_dgov_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_ts1
196
VAR_ts2
213
VAR_pl
15
VAR_targetmolecule
ssu
VAR_domain
b
EOF
python3 dgovser.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
cat userFiles/dgovseries_${CODE}.csv
rm -f userFiles/*${CODE}*
'
```

**Expected:** CSV with 4 probes, ΔGov values around -13 to -15 kcal/mol

---

### 6. Formamide Curve Generator

**Web UI Test:**
1. Navigate to **Formamide Curve Generator** page (formamide.html)
2. Set Temperature: `46`, [Na+]: `1`, [Probe]: `250`
3. Select Target Molecule: **Small Subunit rRNA**, Domain: **Bacteria**
4. In row 1, enter Probe: `GCTGCCTCCCGTAGGAGTCTGGAC` and paste E. coli 16S as organism
5. Check the checkbox for row 1
6. Submit and verify alignment display, formamide curve plot, and CSV download

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_fa_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_Po
250
VAR_targetmolecule
ssu
VAR_domain
b
VAR_probes
GCTGCCTCCCGTAGGAGTCTGGAC
VAR_organisms
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
EOF
python3 formamide.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
ls -la userFiles/faplot_${CODE}.png userFiles/facurve_${CODE}.csv
rm -f userFiles/*${CODE}*
'
```

**Expected:**
- Output file with probe alignment display
- `faplot_CODE.png` - formamide dissociation curve plot
- `facurve_CODE.csv` - CSV data for the curve
- [FA]m (melting formamide) ≈ 65% for EUB338 probe

---

### 7. Mismatch Analysis

Tests probe behavior with perfect match target vs mismatched non-target.

**Web UI Test:**
1. Navigate to **Mismatch Analysis** page (mismatch.html)
2. Set Temperature: `46`, [Na+]: `1`, [Probe]: `250`
3. Enter Probe Sequence: `GCTGCCTCCCGTAGGAGTCTGGAC`
4. Select Target Molecule: **Small Subunit rRNA**, Domain: **Bacteria**
5. Paste E. coli 16S sequence as Target Organism (perfect match)
6. For Non-Target Organism, paste E. coli 16S but change positions 346-347 from `AC` to `AA` (creates 2 mismatches in probe binding region)
7. Submit and verify:
   - Two alignment displays (PM and MM)
   - Thermodynamic table showing ΔG differences
   - Formamide dissociation curve

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_mm_$$"
# Non-target has 2 mismatches at positions 346-347 (AC→AA in probe binding region)
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_Po
250
VAR_ipprobesequence
GCTGCCTCCCGTAGGAGTCTGGAC
VAR_targetmolecule
ssu
VAR_domain
b
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_mismatch
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTAAGGCAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
EOF
python3 mismatch.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
ls -la userFiles/faplot_${CODE}.png
rm -f userFiles/*${CODE}*
'
```

**Expected:**
- Perfect Match (PM): 0 mismatches, ΔG₁ ≈ -32.6 kcal/mol
- Mismatch (MM): 2 mismatches, ΔG₁ ≈ -23.8 kcal/mol
- ΔΔG₁ ≈ 8.9 kcal/mol (destabilization due to mismatches)
- `faplot_CODE.png` - comparative formamide dissociation curves

---

### 8. Competitor Analysis

Tests probe and competitor oligo binding to target and non-target sequences.

**Web UI Test:**
1. Navigate to **Competitor Analysis** page (competitor.html)
2. Set Temperature: `46`, [Na+]: `1`, [Probe]: `250`, [Competitor]: `5000`
3. Enter Probe Sequence: `GCTGCCTCCCGTAGGAGTCTGGAC`
4. Enter Competitor Sequence: `GCAGCCACACTGGAACTGAGACAC`
5. Select Target Molecule: **Small Subunit rRNA**, Domain: **Bacteria**
6. Paste E. coli 16S sequence as both Target and Non-Target Organism
7. Submit and verify:
   - Four alignment displays (probe-target, probe-nontarget, competitor-target, competitor-nontarget)
   - Thermodynamic values table
   - Formamide curve with multiple traces

**CLI Test:**
```bash
docker exec -w /var/www/html mathfish bash -c '
CODE="test_comp_$$"
cat > userFiles/inputVars_${CODE}.txt << EOF
VAR_T
46
VAR_NA
1
VAR_Po
250
VAR_Co
5000
VAR_probe
GCTGCCTCCCGTAGGAGTCTGGAC
VAR_compe
GCAGCCACACTGGAACTGAGACAC
VAR_targetmolecule
ssu
VAR_domain
b
VAR_organism
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
VAR_nontarget
AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGCAGCTTGCTGCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTAGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACACG
EOF
python3 competitor.py "$CODE"
cat userFiles/outputVars_${CODE}.txt
ls -la userFiles/faplot_${CODE}.png
rm -f userFiles/*${CODE}*
'
```

**Expected:**
- Four alignment displays in output
- Thermodynamic values for all probe/competitor × target/nontarget combinations
- Probe-Target: 0 mismatches (perfect match)
- Competitor binds at different site with mismatches
- `faplot_CODE.png` - multi-trace formamide dissociation curves


## Parallel load (production)

`tests/run_parallel_load.sh <N> <outdir>` sends N long ΔG°3 series runs (target molecule = Other, 2,590 nt,
about 211 s each alone) and one short ΔG°1 series to https://mathfish.wei.wisc.edu at once, and prints each
request's time, HTTP code, probe count and whether the time-limit warning showed. It loads production: each
long run keeps one of mathfish-1's 3 CPUs busy for about 3.5 min. Results and reading:
`internal/docs/2026-12-07_parallel-runs.md`.
