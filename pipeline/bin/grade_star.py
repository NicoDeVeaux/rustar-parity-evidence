#!/usr/bin/env python3
"""Grade one STAR-style output directory against another, written independently of ruSTAR's own test/parity_compare.py.

  grade_star.py align GOLD CAND LABEL OUT.json   every file in either directory gets PASS, FAIL or UNKNOWN
  grade_star.py index GOLD CAND LABEL OUT.json   genome index, byte for byte
  grade_star.py selftest DIR OUT.json            planted faults must FAIL, a valid reordering must PASS

A file present on one side only FAILs. Files with no comparator are compared byte for byte, never skipped.
"""
import collections
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile

# Run logs and scratch: excluded, each with its reason.
EXCLUDE = {
    'Log.out': 'run log: command line, paths, timings',
    'Log.progress.out': 'run log: timings',
    'Log.std.out': 'stdout copy',
    'stdout.txt': 'captured stdout',
    'stderr.txt': 'captured stderr',
    'exit.txt': 'graded separately as the exit status',
    'cmd.txt': 'command line differs by binary path',
}
EXCLUDE_DIRS = {'_STARtmp': 'scratch', '_STARgenome': 'on-the-fly genome files, internal'}
INDEX_EXCLUDE = {'Log.out': 'run log', 'genomeParameters.txt': 'records the command line and versionGenome'}
LOG_TIMING = ('Started job on', 'Started mapping on', 'Finished on', 'Mapping speed')
ALIGN = ('.sam', '.bam')
LINES = ('SJ.out.tab', 'Chimeric.out.junction', '.bg')
DIFF_READS = 500  # reads whose full records are written to the .diff.tsv evidence file


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def walk(root):
    found = {}
    for d, dirs, files in os.walk(root):
        rel_d = os.path.relpath(d, root)
        dirs[:] = sorted(x for x in dirs if x not in EXCLUDE_DIRS)
        for f in files:
            found[os.path.normpath(os.path.join(rel_d, f))] = os.path.join(d, f)
    return found


def sam_lines(path):
    proc = subprocess.run(['samtools', 'view', '-h', path], capture_output=True, check=True)
    return proc.stdout.decode().splitlines()


def cmp_alignments(a, b):
    la, lb = sam_lines(a), sam_lines(b)
    def split(lines):
        head = [x for x in lines if x.startswith('@') and not x.startswith(('@PG', '@CO'))]
        reads = collections.defaultdict(collections.Counter)
        loose = collections.defaultdict(collections.Counter)
        for x in lines:
            if x.startswith('@'):
                continue
            f = x.split('\t')
            reads[f[0]][x] += 1
            g = list(f)
            g[1] = str(int(g[1]) & ~0x100)
            loose[f[0]]['\t'.join(g[:11] + sorted(g[11:]))] += 1
        return head, reads, loose
    ha, ra, xa = split(la)
    hb, rb, xb = split(lb)
    n_a = sum(sum(c.values()) for c in ra.values())
    n_b = sum(sum(c.values()) for c in rb.values())
    same = sum(sum((ra[q] & rb[q]).values()) for q in ra.keys() & rb.keys())
    differ = sorted(q for q in ra.keys() | rb.keys() if ra.get(q) != rb.get(q))
    loose_differ = sorted(q for q in xa.keys() | xb.keys() if xa.get(q) != xb.get(q))
    detail = {'records_gold': n_a, 'records_cand': n_b, 'records_identical': same,
              'reads': len(ra.keys() | rb.keys()), 'reads_differing': len(differ),
              'reads_differing_ignoring_0x100_and_tag_order': len(loose_differ),
              'header_equal': ha == hb, 'examples': []}
    for q in differ[:5]:
        detail['examples'].append({'read': q, 'gold': sorted(ra.get(q, {})), 'cand': sorted(rb.get(q, {}))})
    detail['_diff'] = [(side, rec) for q in differ[:DIFF_READS]
                       for side, r in (('gold', ra), ('cand', rb)) for rec in sorted(r.get(q, collections.Counter()).elements())]
    if ha != hb:
        detail['header_gold_only'] = sorted(set(ha) - set(hb))[:10]
        detail['header_cand_only'] = sorted(set(hb) - set(ha))[:10]
    if n_a == 0:
        return 'UNKNOWN', 'gold has no records', detail
    ok = ha == hb and not differ
    return ('PASS' if ok else 'FAIL'), ('records and header identical' if ok else 'records or header differ'), detail


def read_text(path):
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as f:
        return f.read().splitlines()


def cmp_line_multiset(a, b, drop=()):
    la = [x for x in read_text(a) if not x.strip().startswith(drop)] if drop else read_text(a)
    lb = [x for x in read_text(b) if not x.strip().startswith(drop)] if drop else read_text(b)
    ca, cb = collections.Counter(la), collections.Counter(lb)
    detail = {'lines_gold': len(la), 'lines_cand': len(lb), 'shared': sum((ca & cb).values()),
              'order_identical': la == lb,
              'gold_only': sorted((ca - cb).elements())[:5], 'cand_only': sorted((cb - ca).elements())[:5]}
    if not la:
        return 'UNKNOWN', 'gold file is empty', detail
    return ('PASS' if ca == cb else 'FAIL'), ('same lines' if ca == cb else 'lines differ'), detail


def cmp_fastq(a, b):
    def recs(p):
        x = read_text(p)
        return collections.Counter(tuple(x[i:i + 4]) for i in range(0, len(x), 4))
    ra, rb = recs(a), recs(b)
    detail = {'records_gold': sum(ra.values()), 'records_cand': sum(rb.values()), 'shared': sum((ra & rb).values()),
              'gold_only': [list(r) for r in list((ra - rb).elements())[:3]],
              'cand_only': [list(r) for r in list((rb - ra).elements())[:3]]}
    return ('PASS' if ra == rb else 'FAIL'), ('same reads' if ra == rb else 'reads differ'), detail


def cmp_bytes(a, b):
    sa, sb = sha(a), sha(b)
    return ('PASS' if sa == sb else 'FAIL'), 'byte comparison (no semantic comparator)', {'gold': sa[:12], 'cand': sb[:12]}


def compare_file(name, a, b):
    base = os.path.basename(name)
    if base.endswith(ALIGN):
        return cmp_alignments(a, b)
    if base == 'Log.final.out':
        return cmp_line_multiset(a, b, drop=LOG_TIMING)
    if base.startswith('Unmapped.out.mate'):
        return cmp_fastq(a, b)
    if base == 'ReadsPerGene.out.tab':
        st, why, d = cmp_line_multiset(a, b)
        if st == 'PASS' and not d['order_identical']:
            return 'FAIL', 'same lines in a different gene order', d
        return st, why, d
    if base.endswith(LINES):
        return cmp_line_multiset(a, b)
    return cmp_bytes(a, b)


def grade_dirs(gold, cand, label, excluded_names, excluded_dirs=None):
    fa, fb = walk(gold), walk(cand)
    files = []
    for name in sorted(fa.keys() | fb.keys()):
        base = os.path.basename(name)
        if base in excluded_names:
            files.append({'file': name, 'status': 'EXCLUDED', 'reason': excluded_names[base]})
            continue
        if name not in fa or name not in fb:
            files.append({'file': name, 'status': 'FAIL', 'reason': 'only in ' + ('gold' if name in fa else 'candidate')})
            continue
        try:
            st, why, detail = compare_file(name, fa[name], fb[name])
        except Exception as e:  # a crash is never a PASS
            st, why, detail = 'UNKNOWN', f'comparator error: {e!r}', {}
        diff = detail.pop('_diff', None)
        if diff:
            detail['diff_reads_written'] = min(detail['reads_differing'], DIFF_READS)
            files.append({'file': name, 'status': st, 'reason': why, 'detail': detail, '_diff': diff})
        else:
            files.append({'file': name, 'status': st, 'reason': why, 'detail': detail})
    graded = [f for f in files if f['status'] != 'EXCLUDED']
    if not graded:
        verdict = 'UNKNOWN'
    elif any(f['status'] == 'FAIL' for f in graded):
        verdict = 'FAIL'
    elif any(f['status'] == 'UNKNOWN' for f in graded):
        verdict = 'UNKNOWN'
    else:
        verdict = 'PASS'
    return {'label': label, 'verdict': verdict, 'files': files}


def exit_status(d):
    p = os.path.join(d, 'exit.txt')
    return open(p).read().strip() if os.path.exists(p) else None


def tail(p, n=2000):
    if not os.path.exists(p):
        return None
    with open(p, 'rb') as fh:
        return fh.read()[-n:].decode('utf-8', 'replace')


def align(gold, cand, label, out):
    report = grade_dirs(gold, cand, label, EXCLUDE)
    eg, ec = exit_status(gold), exit_status(cand)
    report['exit'] = {'gold': eg, 'cand': ec}
    for side, d, code in (('gold', gold, eg), ('cand', cand, ec)):
        if code != '0':
            report.setdefault('failure_output', {})[side] = {
                f: tail(os.path.join(d, f)) for f in ('stdout.txt', 'stderr.txt')}
    if eg != '0':
        report['verdict'] = 'UNKNOWN'
        report['note'] = 'gold run did not exit 0'
    elif ec != '0':
        report['verdict'] = 'FAIL'
        report['note'] = 'candidate did not exit 0'
    rows = [(f['file'], side, rec) for f in report['files'] for side, rec in f.pop('_diff', [])]
    if rows:
        with open(out[:-len('.json')] + '.diff.tsv', 'w') as fh:
            fh.write('file\tside\trecord\n')
            fh.writelines(f'{fn}\t{side}\t{rec}\n' for fn, side, rec in rows)
    json.dump(report, open(out, 'w'), indent=1)


def index(gold, cand, label, out):
    json.dump(grade_dirs(gold, cand, label, INDEX_EXCLUDE), open(out, 'w'), indent=1)


def selftest(d, out):
    """Copy a real gold directory, plant one fault per comparator, and check each is caught."""
    results = []
    tmp = tempfile.mkdtemp()
    def trial(name, mutate, expect):
        work = os.path.join(tmp, name)
        shutil.copytree(d, work)
        target = mutate(work)
        if target is None:
            results.append({'control': name, 'expect': expect, 'got': 'NOT-APPLICABLE'})
            return
        got = grade_dirs(d, work, name, EXCLUDE)['verdict']
        results.append({'control': name, 'expect': expect, 'got': got, 'ok': got == expect})
        shutil.rmtree(work)
    def first(work, suffix):
        for f in sorted(os.listdir(work)):
            if f.endswith(suffix):
                return os.path.join(work, f)
        return None
    def edit_lines(path, fn):
        lines = read_text(path)
        lines = fn(lines)
        open(path, 'w').write('\n'.join(lines) + '\n')
        return path
    def sam_pos(work):
        p = first(work, 'Aligned.out.sam')
        if not p:
            return None
        def fn(lines):
            for i, x in enumerate(lines):
                if not x.startswith('@'):
                    f = x.split('\t'); f[3] = str(int(f[3]) + 1); lines[i] = '\t'.join(f); break
            return lines
        return edit_lines(p, fn)
    def sam_tag(work):
        p = first(work, 'Aligned.out.sam')
        if not p:
            return None
        def fn(lines):
            for i, x in enumerate(lines):
                if not x.startswith('@') and '\tnM:i:' in x:
                    lines[i] = x.replace('\tnM:i:', '\tnM:i:9'); break
            return lines
        return edit_lines(p, fn)
    def sam_drop(work):
        p = first(work, 'Aligned.out.sam')
        if not p:
            return None
        def fn(lines):
            body = [i for i, x in enumerate(lines) if not x.startswith('@')]
            del lines[body[len(body) // 2]]
            return lines
        return edit_lines(p, fn)
    def sam_shuffle(work):
        p = first(work, 'Aligned.out.sam')
        if not p:
            return None
        def fn(lines):
            head = [x for x in lines if x.startswith('@')]
            body = [x for x in lines if not x.startswith('@')]
            random.Random(7).shuffle(body)
            return head + body
        return edit_lines(p, fn)
    def sj_count(work):
        p = first(work, 'SJ.out.tab')
        if not p:
            return None
        def fn(lines):
            f = lines[0].split('\t'); f[6] = str(int(f[6]) + 1); lines[0] = '\t'.join(f)
            return lines
        return edit_lines(p, fn)
    def sj_shuffle(work):
        p = first(work, 'SJ.out.tab')
        if not p:
            return None
        return edit_lines(p, lambda l: list(reversed(l)))
    def log_value(work):
        p = first(work, 'Log.final.out')
        if not p:
            return None
        def fn(lines):
            for i, x in enumerate(lines):
                if 'Uniquely mapped reads number' in x:
                    k, v = x.split('|'); lines[i] = k + '|\t' + str(int(v) + 1); break
            return lines
        return edit_lines(p, fn)
    def extra_file(work):
        p = os.path.join(work, 'Extra.out.tab')
        open(p, 'w').write('x\n')
        return p
    trial('sam-pos+1', sam_pos, 'FAIL')
    trial('sam-tag-edit', sam_tag, 'FAIL')
    trial('sam-drop-record', sam_drop, 'FAIL')
    trial('sam-shuffle', sam_shuffle, 'PASS')
    trial('sj-count+1', sj_count, 'FAIL')
    trial('sj-reversed', sj_shuffle, 'PASS')
    trial('log-unique+1', log_value, 'FAIL')
    trial('extra-file', extra_file, 'FAIL')
    shutil.rmtree(tmp, ignore_errors=True)
    applicable = [r for r in results if r['got'] != 'NOT-APPLICABLE']
    verdict = 'PASS' if applicable and all(r['ok'] for r in applicable) else 'FAIL'
    json.dump({'label': 'selftest', 'verdict': verdict, 'controls': results}, open(out, 'w'), indent=1)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    if cmd == 'align' and len(sys.argv) == 6:
        align(*sys.argv[2:])
    elif cmd == 'index' and len(sys.argv) == 6:
        index(*sys.argv[2:])
    elif cmd == 'selftest' and len(sys.argv) == 4:
        selftest(*sys.argv[2:])
    else:
        sys.exit(__doc__)
