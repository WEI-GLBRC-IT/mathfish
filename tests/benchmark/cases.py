"""Write the benchmark's case list as JSON: one entry per run of a mathFISH script.

WHAT: probes inside each reference domain, across each domain boundary and at both ends;
the three ways of giving the probe site; partial targets; wrong molecule or domain labels;
mismatch, competitor, formamide and series runs. Built from web/inputFiles/ref-*.txt and
domain-*.txt, with no randomness, so the same code always writes the same list.
WHY: Safak Yilmaz's 2026-12-08 request to compare the current code with the code as it ran
before 2026-11-19 (internal/docs/2026-12-08_old-vs-new-benchmark.md).

Usage: python3 tests/benchmark/cases.py web/inputFiles > cases.json
"""
import json
import os
import sys

REFS = ['bssu', 'assu', 'essu', 'blsu', 'alsu', 'elsu']   # domain letter + molecule
ORG = {'b': 'Bacteria', 'a': 'Archaea', 'e': 'Eukarya'}
COMP = str.maketrans('ACGT', 'TGCA')
SWAP = {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}          # one-base change for mismatches
PL = 20                                                    # probe length


def load(inputs):
    refs, doms = {}, {}
    for r in REFS:
        with open(os.path.join(inputs, f'ref-{r}.txt')) as f:
            # The files hold spaces and CR LF line ends: keep the bases only.
            refs[r] = ''.join(f.read().split()).upper()
        with open(os.path.join(inputs, f'domain-{r}.txt')) as f:
            doms[r] = [tuple(int(x) for x in line.split()) for line in f if line.strip()]
        assert doms[r][-1][1] == len(refs[r]), (r, doms[r][-1], len(refs[r]))
    return refs, doms


def rc(s):
    return s[::-1].translate(COMP)


def site_seq(seq, a, b):
    return seq[a - 1:b]


def mid_site(d):
    s, e = d
    a = (s + e) // 2 - PL // 2 + 1
    return a, a + PL - 1


def boundary_site(d):
    e = d[1]
    return e - PL // 2 + 1, e + PL // 2       # 10 nt in this domain, 10 nt in the next


def mutate(seq, pos, kind):
    """pos is 1-based. kind: 'sub' one base, 'sub2' two adjacent bases, 'del' delete one base."""
    i = pos - 1
    if kind == 'sub':
        return seq[:i] + SWAP[seq[i]] + seq[i + 1:]
    if kind == 'sub2':
        return seq[:i] + SWAP[seq[i]] + SWAP[seq[i + 1]] + seq[i + 2:]
    if kind == 'del':
        return seq[:i] + seq[i + 1:]
    raise ValueError(kind)


cases = []


def add(name, script, group, note, **v):
    assert name.replace('_', '').isalnum() and name not in {c['name'] for c in cases}, name
    for k in ('organism', 'mismatch', 'nontarget'):
        assert len(v.get(k, '')) <= 3500, (name, k)     # the forms' own cap
    cases.append({'name': name, 'script': script, 'group': group, 'note': note,
                  'vars': [[k, str(x)] for k, x in v.items()]})


def general(name, group, note, org, mol, dom, entry='p', site=None, probe=None, T=46, NA=1, Po=250, agree=None):
    a, b = site
    v = dict(T=T, NA=NA, Po=Po, entry=entry, ts1='NA', ts2='NA', iptargetsequence='NA', ipprobesequence='NA')
    if entry == 'p':
        v['ipprobesequence'] = probe or rc(site_seq(org, a, b))
    elif entry == 't':
        v['ts1'], v['ts2'] = a, b
    else:
        v['iptargetsequence'] = site_seq(org, a, b)
    v.update(targetmolecule=mol, domain=dom, organism=org)
    add(name, 'general.py', group, note, **v)
    if agree:
        cases[-1]['agree'] = agree


def series(script, name, group, note, org, frame, pl=15, mol=None, dom=None):
    v = dict(T=46, NA=1, organism=org, ts1=frame[0], ts2=frame[1], pl=pl)
    if mol:
        v.update(targetmolecule=mol, domain=dom)
    add(name, script, group, note, **v)


def build(inputs):
    refs, doms = load(inputs)
    # 1. General Analysis on each whole reference: every domain's middle, every boundary, both ends.
    for r in REFS:
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        for i, d in enumerate(D):
            general(f'gen_{r}_mid_d{i+1}', 'general_whole', f'{ORG[dom]} {mol.upper()}, middle of domain {i+1}',
                    R, mol, dom, site=mid_site(d), agree=f'{r}_mid_d{i+1}' if i == 0 else None)
        for i in range(len(D) - 1):
            general(f'gen_{r}_bnd_d{i+1}d{i+2}', 'general_whole',
                    f'{ORG[dom]} {mol.upper()}, across the domain {i+1}/{i+2} boundary',
                    R, mol, dom, site=boundary_site(D[i]), agree=f'{r}_bnd_d1d2' if i == 0 else None)
        general(f'gen_{r}_first20', 'general_whole', f'{ORG[dom]} {mol.upper()}, first {PL} bases', R, mol, dom, site=(1, PL))
        general(f'gen_{r}_last20', 'general_whole', f'{ORG[dom]} {mol.upper()}, last {PL} bases', R, mol, dom,
                site=(len(R) - PL + 1, len(R)))
    # 2. The same two sites by target-site positions (t) and by target-site sequence (s).
    for r in REFS:
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        for label, site in (('mid_d1', mid_site(D[0])), ('bnd_d1d2', boundary_site(D[0]))):
            for entry in ('t', 's'):
                general(f'ent{entry}_{r}_{label}', 'entry_methods',
                        f'{ORG[dom]} {mol.upper()}, {label}, site given by ' + ('positions' if entry == 't' else 'target-site sequence'),
                        R, mol, dom, entry=entry, site=site, agree=f'{r}_{label}')
    # 3. Partial targets: cut at the 5' or 3' end mid-domain, a piece inside one domain, a piece across one boundary.
    for r in REFS:
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        n = len(D)

        def piece(name, note, start, end, site):
            T_ = R[start - 1:end]
            a, b = site
            assert start <= a and b <= end, (name, start, end, site)
            general(name, 'partial', note, T_, mol, dom, site=(a - start + 1, b - start + 1))
        c2 = (D[1][0] + D[1][1]) // 2
        piece(f'part_{r}_cut5', f'{ORG[dom]} {mol.upper()}, starts mid domain 2 (ref {c2}), probe mid domain 3',
              c2, len(R), mid_site(D[2]))
        cn = (D[n - 2][0] + D[n - 2][1]) // 2
        piece(f'part_{r}_cut3', f'{ORG[dom]} {mol.upper()}, ends mid domain {n-1} (ref {cn}), probe mid domain 2',
              1, cn, mid_site(D[1]))
        piece(f'part_{r}_inside', f'{ORG[dom]} {mol.upper()}, piece inside domain 2 (ref {D[1][0]+10}-{D[1][1]-10})',
              D[1][0] + 10, D[1][1] - 10, mid_site(D[1]))
        c3 = (D[2][0] + D[2][1]) // 2
        piece(f'part_{r}_across', f'{ORG[dom]} {mol.upper()}, piece mid domain 2 to mid domain 3, probe on the 2/3 boundary',
              c2, c3, boundary_site(D[1]))
    # 3b. The same piece inside domain 2 (its domain starts before the sequence does) in the other tools that
    # fold a domain: the shape the 2026-11-19 fix changed, which General Analysis alone would not cover.
    R, D = refs['bssu'], doms['bssu']
    s0, e0 = D[1][0] + 10, D[1][1] - 10
    P = R[s0 - 1:e0]
    a, b = mid_site(D[1])
    a, b = a - s0 + 1, b - s0 + 1
    probe = rc(site_seq(P, a, b))
    PM = mutate(P, a + 9, 'sub')
    add('part_mm_bssu_inside', 'mismatch.py', 'partial', 'Mismatch, piece inside Bacteria SSU domain 2, 1 mismatch',
        T=46, NA=1, Po=250, ipprobesequence=probe, targetmolecule='ssu', domain='b', organism=P, mismatch=PM)
    add('part_comp_bssu_inside', 'competitor.py', 'partial', 'Competitor, piece inside Bacteria SSU domain 2',
        T=46, NA=1, Po=250, Co=5000, probe=probe, compe=rc(site_seq(PM, a, b)),
        targetmolecule='ssu', domain='b', organism=P, nontarget=PM)
    add('part_fa_bssu_inside', 'formamide.py', 'partial', 'Formamide, 1 row, piece inside Bacteria SSU domain 2',
        T=46, NA=1, Po=250, targetmolecule='ssu', domain='b', probes=probe, organisms=P)
    for script, tag in (('dg3.py', 'dg3'), ('dgovser.py', 'dgov')):
        series(script, f'part_{tag}_bssu_inside', 'partial', f'{tag} series, piece inside Bacteria SSU domain 2',
               P, (a, a + 17), mol='ssu', dom='b')
    # 4. Wrong labels: each reference under the other molecule; Bacteria under Archaea; Eukarya under Bacteria; Other.
    other = {'ssu': 'lsu', 'lsu': 'ssu'}
    for r in REFS:
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        general(f'wrong_{r}_as_{other[mol]}', 'wrong_label', f'{ORG[dom]} {mol.upper()} sent as {other[mol].upper()}',
                R, other[mol], dom, site=mid_site(D[1]))
    for r, d2 in (('bssu', 'a'), ('blsu', 'a'), ('essu', 'b'), ('elsu', 'b')):
        R, D, mol = refs[r], doms[r], r[1:]
        general(f'wrong_{r}_as_{d2}', 'wrong_label', f'{ORG[r[0]]} {mol.upper()} sent with domain {ORG[d2]}',
                R, mol, d2, site=mid_site(D[1]))
    for r in ('bssu', 'assu', 'essu'):
        R, D = refs[r], doms[r]
        general(f'other_{r}', 'wrong_label', f'{ORG[r[0]]} SSU with target molecule = Other (whole sequence folded)',
                R, 'other', 'NA', site=mid_site(D[0]))
    # 5. Mismatch Analysis: target = reference, non-target = reference changed inside the probe site.
    for r in ('bssu', 'assu', 'essu'):
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        a, b = mid_site(D[1])
        probe = rc(site_seq(R, a, b))
        for kind, pos, note in (('sub', a + 9, '1 mismatch, middle of the site'),
                                ('sub', a, '1 mismatch, first base of the site'),
                                ('sub', b, '1 mismatch, last base of the site'),
                                ('sub2', a + 9, '2 adjacent mismatches'),
                                ('del', a + 9, '1-base deletion in the site')):
            tag = f'{kind}{pos - a + 1}'
            add(f'mm_{r}_{tag}', 'mismatch.py', 'mismatch', f'{ORG[dom]} {mol.upper()} domain 2: {note}',
                T=46, NA=1, Po=250, ipprobesequence=probe, targetmolecule=mol, domain=dom,
                organism=R, mismatch=mutate(R, pos, kind))
    for r in ('blsu', 'alsu', 'elsu'):
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        a, b = boundary_site(D[2])
        add(f'mm_{r}_bnd_sub10', 'mismatch.py', 'mismatch',
            f'{ORG[dom]} LSU, site across the domain 3/4 boundary, 1 mismatch in the middle',
            T=46, NA=1, Po=250, ipprobesequence=rc(site_seq(R, a, b)), targetmolecule=mol, domain=dom,
            organism=R, mismatch=mutate(R, a + 9, 'sub'))
    # 6. Competitor Analysis: competitor = perfect match to the non-target, which has 1 mismatch in the site.
    for r in ('bssu', 'assu', 'blsu', 'elsu'):
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        for label, (a, b) in (('mid', mid_site(D[1])), ('bnd', boundary_site(D[1]))):
            NT = mutate(R, a + 9, 'sub')
            add(f'comp_{r}_{label}', 'competitor.py', 'competitor',
                f'{ORG[dom]} {mol.upper()}, site ' + ('mid domain 2' if label == 'mid' else 'across the 2/3 boundary'),
                T=46, NA=1, Po=250, Co=5000, probe=rc(site_seq(R, a, b)), compe=rc(site_seq(NT, a, b)),
                targetmolecule=mol, domain=dom, organism=R, nontarget=NT)
    # 7. Formamide curves: 1 to 5 rows, mixed organisms (whole, partial, one mismatch).
    for r, nrows in (('bssu', 1), ('bssu', 2), ('bssu', 3), ('bssu', 4), ('bssu', 5), ('alsu', 3)):
        R, D, dom, mol = refs[r], doms[r], r[0], r[1:]
        rows = []
        sites = [mid_site(D[0]), boundary_site(D[0]), mid_site(D[1]), boundary_site(D[1]), mid_site(D[2])]
        for k in range(nrows):
            a, b = sites[k]
            if k % 3 == 0:
                org, pa = R, a
            elif k % 3 == 1:
                start = max(1, a - 300)
                org, pa = R[start - 1:b + 300], a - start + 1
            else:
                org, pa = mutate(R, a + 9, 'sub'), a
            rows.append((rc(site_seq(R, a, b)), org))
        add(f'fa_{r}_{nrows}rows', 'formamide.py', 'formamide', f'{ORG[dom]} {mol.upper()}, {nrows} row(s)',
            T=46, NA=1, Po=250, targetmolecule=mol, domain=dom,
            probes=';'.join(p for p, _ in rows), organisms=';'.join(o for _, o in rows))
    # 8. Series: 18-nt frame, 15-nt probes (4 probes): mid domain, across a boundary, at the 3' end, on a partial
    # sequence, and target molecule = Other on the first 800 bases.
    R, D = refs['bssu'], doms['bssu']
    m = mid_site(D[1])[0]
    e = D[0][1]
    frames = [('mid', R, (m, m + 17), 'mid domain 2'),
              ('bnd', R, (e - 8, e + 9), 'across the 1/2 boundary'),
              ('end3', R, (len(R) - 17, len(R)), "last 18 bases"),
              ('part', R[D[1][0] - 1:], (m - D[1][0] + 1, m - D[1][0] + 18), 'sequence starting at domain 2')]
    for script, tag in (('dg1.py', 'dg1'), ('dg2.py', 'dg2'), ('dg3.py', 'dg3'), ('dgovser.py', 'dgov')):
        mol = ('ssu', 'b') if tag in ('dg3', 'dgov') else (None, None)
        for label, org, fr, note in frames:
            series(script, f'ser_{tag}_bssu_{label}', 'series', f'{tag} series, Bacteria SSU, {note}', org, fr, mol=mol[0], dom=mol[1])
        series(script, f'ser_{tag}_bssu_other', 'series', f'{tag} series, first 800 bases of Bacteria SSU, Other',
               R[:800], (196, 213), mol=('other' if mol[0] else None), dom=('NA' if mol[0] else None))
    for script, tag in (('dg3.py', 'dg3'), ('dgovser.py', 'dgov')):
        RA, DA = refs['alsu'], doms['alsu']
        e = DA[2][1]
        series(script, f'ser_{tag}_alsu_bnd', 'series', f'{tag} series, Archaea LSU, across the 3/4 boundary',
               RA, (e - 8, e + 9), mol='lsu', dom='a')
    # 9. Other conditions.
    general('cond_bssu_37c', 'conditions', 'Bacteria SSU mid domain 1 at 37 °C', refs['bssu'], 'ssu', 'b',
            site=mid_site(doms['bssu'][0]), T=37)
    general('cond_essu_na05', 'conditions', 'Eukarya SSU mid domain 2 at 0.5 M Na+', refs['essu'], 'ssu', 'e',
            site=mid_site(doms['essu'][1]), NA=0.5)
    R, D = refs['bssu'], doms['bssu']
    a, b = mid_site(D[1])
    add('cond_mm_bssu_37c', 'mismatch.py', 'conditions', 'Mismatch, Bacteria SSU, 1 mismatch, 37 °C, 0.5 M Na+',
        T=37, NA=0.5, Po=250, ipprobesequence=rc(site_seq(R, a, b)), targetmolecule='ssu', domain='b',
        organism=R, mismatch=mutate(R, a + 9, 'sub'))
    add('cond_fa_bssu_na05', 'formamide.py', 'conditions', 'Formamide, Bacteria SSU, 1 row, 0.5 M Na+, 37 °C',
        T=37, NA=0.5, Po=250, targetmolecule='ssu', domain='b', probes=rc(site_seq(R, a, b)), organisms=R)
    return cases


if __name__ == '__main__':
    out = build(sys.argv[1])
    assert len(out) <= 250, len(out)
    json.dump(out, sys.stdout, indent=0)
    groups = {}
    for c in out:
        groups[c['group']] = groups.get(c['group'], 0) + 1
    print(f'cases: {len(out)} ' + ' '.join(f'{g}={n}' for g, n in groups.items()), file=sys.stderr)
