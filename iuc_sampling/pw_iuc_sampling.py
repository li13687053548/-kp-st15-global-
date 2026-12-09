#!/usr/bin/env python3
"""Public Pathogenwatch metadata/iuc-detection sampling audit (Python >=3.6).

No sequences, retyping, functional prediction, or causal association tests.
Caches are local-only; --git-publish stages only this run's compact summaries.
"""
import argparse
import collections
import concurrent.futures
import csv
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

BASE = 'https://pathogen.watch'
LOCK = threading.Lock()
NEXT = 0.0


def save_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding='utf8')
    tmp.replace(path)


def fetch(path, cache, payload=None):
    global NEXT
    if cache.exists():
        return json.loads(cache.read_text(encoding='utf8'))
    for attempt in range(3):
        # At most two requests/second across both worker threads.
        with LOCK:
            delay = max(0, NEXT - time.monotonic())
            if delay:
                time.sleep(delay)
            NEXT = time.monotonic() + 0.5
        req = urllib.request.Request(
            BASE + path,
            data=json.dumps(payload).encode() if payload is not None else None,
            headers={'Accept': 'application/json', 'Content-Type': 'application/json',
                     'User-Agent': 'PublicMetadataSamplingAudit/1.0'})
        try:
            with urllib.request.urlopen(req, timeout=30) as response:
                obj = json.load(response)
            save_json(cache, obj)
            return obj
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
            time.sleep(min(30, max(2 ** (attempt + 1), int(exc.headers.get('Retry-After', '0')) if exc.headers.get('Retry-After', '').isdigit() else 0)))
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(2 ** (attempt + 1))


def strval(value):
    return '' if value is None else str(value).strip()


def sampling_year(value):
    s = strval(value)
    if not re.fullmatch(r'(?:19|20)\d{2}(?:-\d{2}(?:-\d{2})?)?', s):
        return ''
    try:
        parts = [int(part) for part in s.split('-')]
        dt.date(*(parts + [1] * (3 - len(parts))))
    except ValueError:
        return ''
    return s[:4]


def screen(row):
    st = strval(row.get('typing'))
    year = sampling_year(row.get('metadataDate'))
    location = strval(row.get('location'))
    match = re.fullmatch(r'([A-Z]{2}) - .+', location)
    country = match.group(1) if match and match.group(1) not in ('XX', 'ZZ') else ''
    reasons = []
    if not re.fullmatch(r'[1-9]\d*', st): reasons.append('ST_missing_or_nonexact')
    if not year: reasons.append('sampling_date_missing_or_noncanonical')
    if not country: reasons.append('country_missing_or_unresolved')
    return st, year, country, ';'.join(reasons)


def walk(node):
    if isinstance(node, dict):
        yield node
        for child in node.get('children', []): yield from walk(child)
    elif isinstance(node, list):
        for child in node: yield from walk(child)


def text(node):
    return ''.join(strval(x.get('value')) for x in walk(node) if x.get('type') == 'text').strip()


def classify(report):
    """Only consume the explicitly labelled Aerobactin lineage/ST report row."""
    rows = []
    for table in walk(report.get('reportAST', [])):
        if table.get('tagName') != 'table': continue
        trs = [n for n in walk(table) if n.get('tagName') == 'tr']
        header = [[text(c) for c in tr.get('children', []) if c.get('tagName') in ('td', 'th')] for tr in trs]
        if not any(c[:3] == ['Factor', 'Lineage', 'ST'] for c in header): continue
        rows.extend(c for c in header if c and c[0] == 'Aerobactin')
    if len(rows) != 1 or len(rows[0]) != 3:
        return 'indeterminate', '', 'missing_duplicate_or_unrecognized_Aerobactin_row'
    lineage, ab_st = rows[0][1:]
    if re.search(r'\biuc\s+(?:\d+|unknown)\b', lineage, re.I):
        return 'detected_reported', lineage, 'reported_detection_not_functional_integrity'
    if lineage == '-' and ab_st == '-':
        return 'not_detected_reported', '-', 'explicit_dashes_in_lineage_and_ST_columns'
    return 'indeterminate', lineage, 'unrecognized_reported_call'


def metadata(row):
    result = {}
    for pair in row.get('metadata') or []:
        if isinstance(pair, (list, tuple)) and len(pair) == 2:
            result[strval(pair[0]).casefold()] = strval(pair[1])
    return result


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader(); writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run-id', default=dt.datetime.now(dt.timezone.utc).strftime('%Y%m%d'))
    ap.add_argument('--pilot-size', type=int, default=500)
    ap.add_argument('--seed', default='pw-iuc-metadata-pilot-v1')
    ap.add_argument('--git-publish', action='store_true')
    ap.add_argument('--deliverables', action='store_true', help='Generate 3 figures, writing draft and integrated report before publication (requires matplotlib)')
    ap.add_argument('--self-check', action='store_true')
    args = ap.parse_args()
    if args.self_check:
        fixture = lambda lineage, st: {'reportAST': [{'tagName': 'table', 'children': [
            {'tagName': 'tr', 'children': [{'tagName': 'th', 'children': [{'type': 'text', 'value': v}]} for v in ['Factor', 'Lineage', 'ST']]},
            {'tagName': 'tr', 'children': [{'tagName': 'td', 'children': [{'type': 'text', 'value': v}]} for v in ['Aerobactin', lineage, st]]}]}]}
        assert classify(fixture('iuc 1 (incomplete)', '1'))[0] == 'detected_reported'
        assert classify(fixture('-', '-'))[0] == 'not_detected_reported'
        assert classify(fixture('-', ''))[0] == 'indeterminate'
        assert classify({})[0] == 'indeterminate'
        assert sampling_year('2020-02-30') == '' and sampling_year('2017-10') == '2017'
        print('PASS: reported-call parser and canonical date validation; no network requested.')
        return
    if args.pilot_size < 1 or not re.fullmatch(r'[A-Za-z0-9_-]+', args.run_id):
        ap.error('pilot-size must be positive; run-id must contain only letters/digits/_/-.')
    if args.deliverables:
        # Fail before any long download if the reporting environment is unavailable.
        import matplotlib
        from build_deliverables import create_package
    root = Path(__file__).resolve().parent
    cache = root / 'cache' / args.run_id
    out = root / 'results' / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    started = dt.datetime.now(dt.timezone.utc).isoformat()
    payload = {'organismId': '573', 'qc': [True]}
    all_rows, pages, after, cursors = [], [], '', set()
    for page in range(1, 10001):
        query = {'limit': 1000, 'sort': 'id'}
        if after: query['after'] = after
        obj = fetch('/api/search/genomes?' + urllib.parse.urlencode(query), cache / ('search_%05d.json' % page), payload)
        batch = obj.get('genomes')
        if not isinstance(batch, list) or not isinstance(obj.get('meta'), dict):
            raise ValueError('Unexpected search response: refusing incomplete census')
        pages.append({'page': page, 'count_reported': obj['meta'].get('count'), 'returned': len(batch)})
        all_rows.extend(batch)
        print('Census page %d: received %d, accumulated %d' % (page, len(batch), len(all_rows)), flush=True)
        after = obj['meta'].get('endCursor', '')
        if not batch or not after: break
        if after in cursors: raise ValueError('Repeated cursor: census not certified complete')
        cursors.add(after)
    else:
        raise ValueError('Page safety limit reached')
    seen, unique = set(), []
    for row in all_rows:
        if row.get('uuid') and row['uuid'] not in seen:
            unique.append(row); seen.add(row['uuid'])
    excluded = collections.Counter()
    eligible, census = [], []
    for row in unique:
        st, year, country, reason = screen(row)
        item = dict(uuid=row['uuid'], name=row.get('name'), ST=st, year=year, country=country,
                    reported_date=row.get('metadataDate'), exclusion_reason=reason,
                    platform_project=row.get('project'), platform_project_is_BioProject=False)
        census.append(item)
        if reason: excluded[reason] += 1
        else: eligible.append(item)
    write_tsv(out/'metadata_screen.tsv', census, ['uuid','name','ST','year','country','reported_date','exclusion_reason','platform_project','platform_project_is_BioProject'])
    # Deterministic outcome-blind uniform sample over eligible platform UUIDs.
    selected = sorted(eligible, key=lambda r: hashlib.sha256((args.seed + ':' + r['uuid']).encode()).hexdigest())[:args.pilot_size]
    save_json(out/'selection_manifest.json', {'seed': args.seed, 'method': 'SHA256 pseudorandom order of UUID; select before retrieving iuc', 'eligible_UUIDs': len(eligible), 'selected_UUIDs': [r['uuid'] for r in selected]})

    def audit(row):
        result = dict(row, BioProject='', BioSample='', source='', status='indeterminate',
                      call='', call_reason='', included=1, QC_verified='', error='')
        try:
            detail = fetch('/api/genomes/details?id=' + row['uuid'], cache/'details'/(row['uuid']+'.json'))
            result.update(BioProject=strval(detail.get('studyAccession')), BioSample=strval(detail.get('sampleAccession')), QC_verified=detail.get('qc'))
            if detail.get('qc') is not True or strval(detail.get('organismId')) != '573' or strval(detail.get('mlst')) != row['ST']:
                result.update(included=0, call_reason='detail_QC_species_or_ST_not_confirmed'); return result
            m = metadata(detail)
            for key in ('isolation source', 'isolation_source', 'sample source', 'specimen', 'source'):
                if m.get(key) and m[key].casefold() not in ('unknown','missing','not provided','na','n/a','-'):
                    result['source'] = m[key].strip().casefold(); break
            report = fetch('/api/genomes/report?id=' + row['uuid'], cache/'reports'/(row['uuid']+'.json'))
            result['status'], result['call'], result['call_reason'] = classify(report)
        except Exception as exc:
            result['error'] = type(exc).__name__ + ': ' + str(exc)
            result['call_reason'] = 'request_or_parse_failed'
            if result['QC_verified'] is not True: result['included'] = 0
        return result

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for i, row in enumerate(pool.map(audit, selected), 1):
            results.append(row)
            if i % 25 == 0: print('Annotation audit %d/%d' % (i, len(selected)), flush=True)
    # Do not replace failures with more samples; preserves outcome-blind selection.
    biosamples = set()
    for row in results:
        bs = row['BioSample']
        if row['included'] and bs:
            if bs in biosamples: row.update(included=0, call_reason='duplicate_BioSample_in_pilot')
            else: biosamples.add(bs)
    fields = ['uuid','name','BioSample','BioProject','ST','year','country','reported_date','source','QC_verified','included','status','call','call_reason','error']
    write_tsv(out/'pilot_records.tsv', results, fields)
    analytic = [r for r in results if r['included']]
    statuses = ['detected_reported','not_detected_reported','indeterminate']
    grouped = []
    for dimension in ['ST','year','country','BioProject']:
        values = sorted({r[dimension] or 'UNRESOLVED' for r in analytic})
        for value in values:
            counts = collections.Counter(r['status'] for r in analytic if (r[dimension] or 'UNRESOLVED') == value)
            denom = counts['detected_reported'] + counts['not_detected_reported']
            grouped.append(dict(dimension=dimension, value=value, **{s: counts[s] for s in statuses},
                                detected_fraction_among_classifiable=counts['detected_reported']/denom if denom else ''))
    write_tsv(out/'descriptive_comparison.tsv', grouped, ['dimension','value']+statuses+['detected_fraction_among_classifiable'])
    support = []
    for project, st in sorted({(r['BioProject'],r['ST']) for r in analytic if re.fullmatch(r'PRJ[EDN][A-Z]?\d+', r['BioProject'])}):
        rr = [r for r in analytic if r['BioProject']==project and r['ST']==st]
        counts = collections.Counter(r['status'] for r in rr)
        pos = [r for r in rr if r['status']=='detected_reported']; neg = [r for r in rr if r['status']=='not_detected_reported']
        cells = lambda rs: collections.Counter((r['year'],r['country']) for r in rs)
        pc,nc = cells(pos),cells(neg); common=set(pc)&set(nc)
        full = lambda rs: collections.Counter((r['year'],r['country'],r['source']) for r in rs if r['source'])
        pf,nf=full(pos),full(neg); joint=set(pf)&set(nf)
        support.append(dict(BioProject=project, ST=st, **{s:counts[s] for s in statuses},
                            shared_year_country_cells=len(common),detected_in_shared_cells=sum(pc[c] for c in common),
                            not_detected_in_shared_cells=sum(nc[c] for c in common),shared_year_country_source_cells=len(joint),
                            source_missing=sum(not r['source'] for r in rr),hospital_patient_overlap='NOT_VERIFIED'))
    support_fields=['BioProject','ST']+statuses+['shared_year_country_cells','detected_in_shared_cells','not_detected_in_shared_cells','shared_year_country_source_cells','source_missing','hospital_patient_overlap']
    write_tsv(out/'BioProject_ST_support.tsv', support, support_fields)
    counts = collections.Counter(r['status'] for r in analytic)
    assert sum(counts.values()) == len(analytic)
    reported_counts = [p['count_reported'] for p in pages]
    manifest = dict(started_utc=started, ended_utc=dt.datetime.now(dt.timezone.utc).isoformat(), query=payload,
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    pages=pages, reported_count_first=reported_counts[0], reported_count_last=reported_counts[-1],
                    unique_UUIDs=len(unique), duplicate_search_UUIDs=len(all_rows)-len(unique),
                    census_count_consistent=len(set(reported_counts))==1 and len(unique)==reported_counts[0],
                    metadata_eligible_UUIDs=len(eligible), metadata_exclusions=dict(excluded),
                    pilot_requested=args.pilot_size,pilot_selected=len(selected),pilot_analyzed=len(analytic),
                    pilot_status_counts=dict(counts),pilot_excluded=len(results)-len(analytic),
                    request_errors=sum(bool(r['error']) for r in results),
                    unit='platform UUID sample; within-pilot BioSample deduplication only; patient independence unverified',
                    limitations='Descriptive pilot, not all eligible records assayed; report dashes are reported not-detected, not experimentally confirmed absence; no causal effects or population prevalence; dates/locations are platform-reported, hospitals unverified; partial loci count detected.')
    save_json(out/'run_manifest.json',manifest)
    mixed = [r for r in support if r['detected_reported'] and r['not_detected_reported']]
    report = '\n'.join([
        '# Pathogenwatch iuc carriage metadata pilot', '',
        'Query: K. pneumoniae taxonomy 573, platform QC=true; exact numeric ST, canonical reported collection date and country required.',
        'Started UTC: '+started,
        'Search UUIDs: %d; metadata-eligible UUIDs: %d.' % (len(unique),len(eligible)),
        'Census count consistent: '+str(manifest['census_count_consistent'])+' (live database is not an immutable snapshot).',
        'Outcome-blind pilot selected: %d; analyzed after verification/dedup: %d.' % (len(selected),len(analytic)),
        'Reported detected: %d; reported not detected: %d; indeterminate: %d.' % tuple(counts[s] for s in statuses),
        'Request errors: %d; excluded pilot records: %d.' % (manifest['request_errors'],manifest['pilot_excluded']),
        'Mixed BioProject x ST groups: %d; with shared year/country cells: %d; with shared year/country/source cells: %d.' % (len(mixed),sum(r['shared_year_country_cells']>0 for r in mixed),sum(r['shared_year_country_source_cells']>0 for r in mixed)),
        '', '## Interpretation limits', manifest['limitations'],
        'No inferential p-values: clinical sampling, repeated patients, clonal dependence and study selection are not resolved.',
        'An empty/missing report is indeterminate, never a negative. Selection is not replenished after failures.',
        'Missing BioProject is retained as unresolved in descriptive comparisons and excluded from verified project strata.',
        'Platform projects such as Always-on are not BioProjects. A shared year/country is not a shared hospital or specimen.',
        'Selection is uniform over eligible platform UUIDs, not over patients or BioSamples; whole-database BioSample deduplication is unverified.',
        'See metadata_screen.tsv, pilot_records.tsv, descriptive_comparison.tsv, BioProject_ST_support.tsv and run_manifest.json.', ''])
    (out/'REPORT.md').write_text(report,encoding='utf8')
    print(report, flush=True)
    if args.deliverables:
        create_package(out)
    if args.git_publish:
        repo=Path(subprocess.check_output(['git','rev-parse','--show-toplevel'],cwd=str(root),universal_newlines=True).strip())
        if subprocess.check_output(['git','diff','--cached','--name-only'],cwd=str(repo),universal_newlines=True).strip():
            raise RuntimeError('Results saved. Existing staged files detected; refusing to include unrelated changes.')
        relative=out.relative_to(repo).as_posix()
        subprocess.run(['git','add','--',relative],cwd=str(repo),check=True)
        staged=subprocess.check_output(['git','diff','--cached','--name-only'],cwd=str(repo),universal_newlines=True).splitlines()
        if any(not p.startswith(relative+'/') for p in staged):
            raise RuntimeError('Unexpected staged path; refusing commit')
        if staged: subprocess.run(['git','commit','-m','Add Pathogenwatch iuc metadata pilot '+args.run_id,'--',relative],cwd=str(repo),check=True)
        push_env = os.environ.copy()
        for key in ('GIT_ASKPASS','VSCODE_GIT_ASKPASS_MAIN','VSCODE_GIT_IPC_HANDLE'):
            push_env.pop(key, None)
        push_env['GIT_TERMINAL_PROMPT'] = '0'
        subprocess.run(['git','push','origin','HEAD'],cwd=str(repo),env=push_env,check=True)
        print('Published compact result files to origin/HEAD. Raw caches were not staged.',flush=True)


if __name__ == '__main__':
    main()
