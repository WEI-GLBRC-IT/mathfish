<?php
// Server-side input checks, shared by the 8 result pages (Safak, 2026-12-06, item 6b).
// WHAT: each page calls these before it writes its input file. A request that fails one gets a short
// "Input error!!" message and nothing runs.
// WHY: the forms check their inputs in the browser, but a request sent without the form (a script or
// a bot) skipped those checks, ran the Python on bad input and ended in "Error encountered" with a
// traceback in log/ (12-04 to 12-07: int('NA'), NoneType, KeyError).
// RULE: every check here accepts at least everything the browser form accepts, so no submission from
// the form is refused. Where the server is looser (letter case, U in probes), the Python handles it.

function mf_input_error($message)
{
    echo "Input error!! " . htmlspecialchars($message, ENT_QUOTES) . ". Please correct the entry and submit again.";
    exit;
}

function mf_post_string($field)
{
    $value = $_POST[$field] ?? null;
    return is_string($value) ? $value : null;
}

// Fields the form always sends with a number (the browser checks each with isNaN).
function mf_require_numbers(array $fields)
{
    foreach ($fields as $field) {
        $value = mf_post_string($field);
        if ($value === null || !is_numeric(trim($value))) {
            mf_input_error("$field must be a number");
        }
    }
}

// Fields the form always sends non-empty (sequences).
function mf_require_present(array $fields)
{
    foreach ($fields as $field) {
        $value = mf_post_string($field);
        if ($value === null || trim($value) === '') {
            mf_input_error("$field is missing");
        }
    }
}

// A select or radio field: one of the form's values. $required=false lets the field be absent
// (domain is not sent when the target molecule is Other).
function mf_require_choice($field, array $allowed, $required = true)
{
    if (!isset($_POST[$field]) && !$required) {
        return;
    }
    $value = mf_post_string($field);
    if ($value === null || !in_array($value, $allowed, true)) {
        mf_input_error("$field must be one of: " . implode(', ', $allowed));
    }
}

// Probe, target-site and competitor sequences: IUPAC codes. The forms allow ABCDGHIKMNRSTVWY and
// spaces; U and lower case are accepted here too. A field may hold an array (formamide's probe[]).
// Absent or empty fields pass: the page decides which ones it needs.
function mf_require_iupac(array $fields)
{
    foreach ($fields as $field) {
        if (!isset($_POST[$field])) {
            continue;
        }
        $values = is_array($_POST[$field]) ? $_POST[$field] : [$_POST[$field]];
        foreach ($values as $value) {
            if (!is_string($value) || !preg_match('/^[ABCDGHIKMNRSTUVWY\s]*$/i', $value)) {
                mf_input_error("$field may hold only IUPAC base codes (A, C, G, T, U, and degenerate codes such as N)");
            }
        }
    }
}

// [Na+] in molar, 0.1 to 1 (every form checks this range). Run after mf_require_numbers.
function mf_require_na_range()
{
    $na = (float) trim(mf_post_string('NA'));
    if ($na < 0.1 || $na > 1) {
        mf_input_error("NA ([Na+]) must be in the 0.1 to 1 M range");
    }
}

// The target site (positions ts1 to ts2) lies inside the sequence, whitespace removed, with the 5' end
// not after the 3' end. $minStart is 1 on the series pages; the General Analysis form lets 0 through.
// Returns the sequence with whitespace removed.
function mf_require_site_inside($sequenceField, $startField, $endField, $minStart = 1)
{
    $sequence = preg_replace('/\s+/', '', mf_post_string($sequenceField) ?? '');
    $start = (int) trim(mf_post_string($startField) ?? '');
    $end = (int) trim(mf_post_string($endField) ?? '');
    $length = strlen($sequence);
    if ($start < $minStart || $end < $start || $end > $length) {
        mf_input_error("the target site ($start to $end) must lie inside the sequence (1 to $length), with the 5' end before the 3' end");
    }
    return $sequence;
}

// Series pages: the target site also holds only A, C, G, T or U. The series forms refuse any other
// letter there; they do not check the rest of the sequence, so neither does this.
function mf_require_site_bases($sequenceField, $startField, $endField)
{
    $sequence = mf_require_site_inside($sequenceField, $startField, $endField);
    $start = (int) trim(mf_post_string($startField));
    $end = (int) trim(mf_post_string($endField));
    if (!preg_match('/^[ACGTU]*$/i', substr($sequence, $start - 1, $end - $start + 1))) {
        mf_input_error("the target site ($start to $end) may hold only A, C, G, T or U");
    }
}
