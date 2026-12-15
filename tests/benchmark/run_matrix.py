"""Run every case in a cases.json through one mathFISH code tree; print one '### <name>' block per case.

WHAT: for each case, writes userFiles/inputVars_<code>.txt the way the PHP pages do, runs
`python3 <script> <code>` in the tree, and prints outputVars plus any series/formamide CSV
(the format of tests/run_cli_tests.sh). A case with no outputVars prints a FAILED line with
the last line of its error log or stderr. Times go to stderr only, so stdout is the same on
every run of the same code.
WHY: the same runner drives the old tree, the new tree and CI (see tests/TESTING.md, "Benchmark").

Usage (inside the container): [MATRIX_JOBS=4] python3 run_matrix.py <tree> <cases.json> [name ...] > out
MATRIX_JOBS runs that many cases at once (default 1). Each case has its own access code and files, so the
output is the same; it is printed in case order once all have run.
"""
import glob
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

CSV_SUFFIXES = ('dg1series', 'dg2series', 'dg3series', 'dgovseries', 'facurve')
TIMEOUT_S = 900


def last_line(text):
    lines = [l for l in (text or '').strip().splitlines() if l.strip()]
    return lines[-1].strip() if lines else ''


def run(tree, case, i):
    # The trailing 'z' keeps one code from being the start of another: without it, case 1's
    # cleanup glob '*bm<pid>x1*' deleted the files of cases 10-19 while they ran (measured
    # 2026-12-15 with MATRIX_JOBS=8: gen_assu_mid_d2, index 10, failed with a TypeError).
    code = f'bm{os.getpid()}x{i}z'
    uf = os.path.join(tree, 'userFiles')
    with open(os.path.join(uf, f'inputVars_{code}.txt'), 'w') as f:
        for k, v in case['vars']:
            f.write(f'VAR_{k}\n{v}\n')
    t0 = time.time()
    try:
        p = subprocess.run(['python3', case['script'], code], cwd=tree, capture_output=True, text=True, timeout=TIMEOUT_S)
        stderr, rc = p.stderr, p.returncode
    except subprocess.TimeoutExpired:
        stderr, rc = f'timed out after {TIMEOUT_S} s', 'timeout'
    secs = time.time() - t0
    block = [f"### {case['name']}"]
    out = os.path.join(uf, f'outputVars_{code}.txt')
    if os.path.exists(out):
        with open(out) as f:
            block.append(f.read())
        for s in CSV_SUFFIXES:
            csv = os.path.join(uf, f'{s}_{code}.csv')
            if os.path.exists(csv):
                with open(csv) as f:
                    block.append(f'--- {s} ---\n' + f.read())
        status = 'ok'
    else:
        err = ''
        elog = os.path.join(tree, 'log', f'error_{code}')
        if os.path.exists(elog):
            with open(elog) as f:
                err = last_line(f.read())
        block.append(f'FAILED rc={rc}: ' + (err or last_line(stderr) or 'no output, no error text'))
        status = 'failed' if rc != 'timeout' else 'timeout'
    for f in glob.glob(os.path.join(uf, f'*{code}*')) + glob.glob(os.path.join(tree, 'log', f'*{code}*')):
        os.remove(f)
    # The access code holds this run's process id: replace it so the same code prints the same text.
    return '\n'.join(block).replace(code, 'CODE').rstrip('\n') + '\n\n', status, secs


def main(tree, cases_path, only):
    tree = os.path.abspath(tree)
    with open(cases_path) as f:
        cases = json.load(f)
    if only:
        cases = [c for c in cases if c['name'] in only]
        missing = set(only) - {c['name'] for c in cases}
        assert not missing, f'unknown case names: {sorted(missing)}'
    os.makedirs(os.path.join(tree, 'userFiles'), exist_ok=True)
    os.makedirs(os.path.join(tree, 'log'), exist_ok=True)
    jobs = max(1, int(os.environ.get('MATRIX_JOBS', '1')))
    counts = {'ok': 0, 'failed': 0, 'timeout': 0}
    start = time.time()

    def one(i):
        text, status, secs = run(tree, cases[i], i)
        print(f'{cases[i]["name"]}\t{status}\t{secs:.1f}', file=sys.stderr, flush=True)
        return text, status
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(one, range(len(cases))))
    for text, status in results:
        sys.stdout.write(text)
        counts[status] += 1
    print(f'cases run: {len(cases)}, answered: {counts["ok"]}, failed: {counts["failed"]}, '
          f'timed out: {counts["timeout"]}, jobs: {jobs}, wall: {time.time() - start:.0f} s', file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
