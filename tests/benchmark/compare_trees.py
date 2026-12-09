"""Compare the old code's run_matrix.py output with the new code's; one verdict per case.

WHAT: sets aside the notes only the new code prints (partial-domain warning, domain coverage
line), fixes the old "seqeuence" typo, then compares text exactly and numbers to 1e-9 relative
(compare_cli_output.py's rule). Also checks that the three ways of giving one probe site
(probe, positions, target-site sequence) give the same numbers in the new code.
Verdicts: same, same + new note, fixed (old failed, new answers), fixed 2026-11-19 (see FIXED_1119), both fail,
REGRESSION (old answered, new fails), TEXT DIFFERS, NUMBERS DIFFER.
Exit status 1 on any REGRESSION, TEXT DIFFERS, NUMBERS DIFFER, entry disagreement or count mismatch.

Usage: python3 compare_trees.py cases.json old.out new.out [report.md]
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from compare_cli_output import CASE, NUMBER, REL_TOL  # noqa: E402

NOTES = {
    'partial-domain warning': re.compile(
        r'<b><u>WARNING: The probe targets a domain.*?folds the entire submitted sequence\.<br><br>', re.S),
    'coverage line': re.compile(r'Reference domains covered by (?:the|each) submitted sequence.*?<br><br>', re.S),
}
OLD_TYPO = ('seqeuence', 'sequence')
# Partial targets whose probe domain (domain 2 or later) starts before the submitted sequence does. Until
# 2026-11-19 the old code mapped that domain's start to 0 and folded only the last base of the submitted
# sequence; UNAFold scores 1 base at 999.999, so ΔG°3 was the 5.0 kcal/mol cap and every result that uses it
# was wrong, with no warning (measured 2026-12-08: 27 one-base folds in the old code over the 17 cases;
# old dg3 series on part_dg3_bssu_inside read 5.0 for all 4 probes, new -8.568 to -7.855).
# These cases get "fixed 2026-11-19" only if nothing outside ΔG°3 and its results moved: the text (alignments,
# messages) must match once the old cap note is removed and "< 0" is read as a number, and every
# mismatch count, ΔG°1 and ΔG°2 must be equal. Anything else stays TEXT DIFFERS / NUMBERS DIFFER.
FIXED_1119 = re.compile(r'^part_(?:\w+_)?(?:bssu|assu|essu|blsu|alsu|elsu)_(?:inside|across)$')
CAP_NOTE = 'Folding free energies are capped'
CAP_NOTE_RX = re.compile(r'<br><br> <b>Note</b>: Folding free energies are capped at 5\.0 kcal/mol\..*?reactions\.', re.S)
# Values that do not use ΔG°3. General and Mismatch: mismatches;ΔG°1;ΔG°2; after each alignment.
# Competitor: 4 ΔG°1 then 4 ΔG°2 after the last alignment.
NOT_DG3 = (re.compile(r'<br>\.+;(\d+);([^;]+);([^;]+);'),
           re.compile(r'<br>\.+;((?:-?\d+\.\d+;){8})'))
FAILED = re.compile(r'^FAILED ', re.M)
BAD = ('REGRESSION', 'TEXT DIFFERS', 'NUMBERS DIFFER')


def blocks(path):
    with open(path) as f:
        return {m.group(1): m.group(2) for m in CASE.finditer(f.read())}


def strip_notes(text):
    found = []
    for name, rx in NOTES.items():
        text, n = rx.subn('', text)
        if n:
            found.append(name)
    return text, found


def numbers_differ(a, b):
    worst, diffs = 0.0, []
    for x, y in zip(map(float, NUMBER.findall(a)), map(float, NUMBER.findall(b))):
        if x == y:
            continue
        rel = abs(x - y) / max(abs(x), abs(y))
        worst = max(worst, rel)
        if rel > REL_TOL:
            diffs.append(f'{x!r} -> {y!r}')
    return diffs, worst


def verdict(old, new):
    of, nf = bool(FAILED.search(old)), bool(FAILED.search(new))
    if of and nf:
        return 'both fail', new.strip()[:160], []
    if of:
        return 'fixed', 'old: ' + old.strip()[:120], []
    if nf:
        return 'REGRESSION', new.strip()[:160], []
    new_s, notes = strip_notes(new)
    old_s = old.replace(*OLD_TYPO)
    if NUMBER.sub('#', old_s) != NUMBER.sub('#', new_s):
        a, b = re.split(r';|<br>|\n', old_s), re.split(r';|<br>|\n', new_s)
        first = next((f'{x[:80]!r} vs {y[:80]!r}' for x, y in zip(a, b) if NUMBER.sub('#', x) != NUMBER.sub('#', y)),
                     f'{len(a)} vs {len(b)} pieces')
        return 'TEXT DIFFERS', first, notes
    diffs, _ = numbers_differ(old_s, new_s)
    if diffs:
        return 'NUMBERS DIFFER', '; '.join(diffs[:5]), notes
    return ('same + new note' if notes else 'same'), '', notes


def only_dg3_moved(old, new):
    """True if old and new differ only in ΔG°3 and the values computed from it (see FIXED_1119)."""
    new_s, _ = strip_notes(new)
    old_s = CAP_NOTE_RX.sub('', old.replace(*OLD_TYPO))
    if NUMBER.sub('#', old_s.replace('< 0', '0')) != NUMBER.sub('#', new_s.replace('< 0', '0')):
        return False
    return all(rx.findall(old_s) == rx.findall(new_s) for rx in NOT_DG3)


def general_numbers(text):
    """DG1, DG2, DG3, DGov, HE, [FA]m from a General Analysis outputVars (fields 2-8 after the alignment).
    Kept as text: [FA]m can read '< 0'."""
    fields = text.split(';')
    return [x.strip() for x in fields[2:8]] if len(fields) >= 8 and not FAILED.search(text) else None


def main(cases_path, old_path, new_path, report_path=None):
    with open(cases_path) as f:
        cases = json.load(f)
    old, new = blocks(old_path), blocks(new_path)
    names = [c['name'] for c in cases]
    problems = []
    for label, got in (('old', old), ('new', new)):
        if list(got) != names:
            missing = [n for n in names if n not in got]
            problems.append(f'{label} output has {len(got)} of {len(names)} cases; missing: {missing[:10]}')
    rows, counts = [], {}
    for c in cases:
        n = c['name']
        if n not in old or n not in new:
            continue
        v, detail, notes = verdict(old[n], new[n])
        if v in ('TEXT DIFFERS', 'NUMBERS DIFFER') and FIXED_1119.match(n) and only_dg3_moved(old[n], new[n]):
            v = 'fixed 2026-11-19'
            detail = ('old ΔG°3 was the 5.0 cap (old shows the cap note); ' if CAP_NOTE in old[n] and CAP_NOTE not in new[n]
                      else 'old used the same one-base fold (this tool prints no cap note); ') + detail
        counts[v] = counts.get(v, 0) + 1
        rows.append((c['group'], n, c['note'], v, ', '.join(notes), detail))
    # The three entry methods must agree in the new code.
    agree = {}
    for c in cases:
        if c.get('agree') and c['name'] in new:
            agree.setdefault(c['agree'], []).append((c['name'], general_numbers(new[c['name']])))
    agree_bad = []
    for key, members in agree.items():
        vals = [v for _, v in members]
        if len(members) != 3 or any(v is None for v in vals) or any(v != vals[0] for v in vals):
            agree_bad.append(f'{key}: ' + ' | '.join(f'{n}={v}' for n, v in members))
    lines = ['| Group | Case | What | Verdict | New notes | Detail |', '|---|---|---|---|---|---|']
    lines += [f'| {g} | `{n}` | {w} | {v} | {no} | {d.replace("|", "/")} |' for g, n, w, v, no, d in rows]
    summary = (f'cases: {len(names)}, compared: {len(rows)}; ' + ', '.join(f'{k}: {v}' for k, v in sorted(counts.items()))
               + f'; entry methods agree: {len(agree) - len(agree_bad)} of {len(agree)}')
    print(summary)
    for p in problems + [f'ENTRY DISAGREES {a}' for a in agree_bad]:
        print('FAIL', p)
    for r in rows:
        if r[3] in BAD:
            print('FAIL', r[3], r[1], r[5])
    if report_path:
        with open(report_path, 'w') as f:
            f.write(summary + '\n\n' + '\n'.join(lines) + '\n')
    bad = problems or agree_bad or any(r[3] in BAD for r in rows) or not rows
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:5]))
