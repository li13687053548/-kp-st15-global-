#!/usr/bin/env python3
"""One-stop Option C1 Dual-Path Public K. pneumoniae iuc Study Pipeline (Python >=3.6).

Scope (100% outcome-blind selection):
  Layer A: 18 Tier-1 multi-year source-rich public BioProjects (n >= 200, span >= 4y,
           >= 2 periods with >= 20 each, >= 5 STs, ENA valid isolation_source >= 50%)
  Layer B: Full deduplicated global census of Top 4 dominant hospital clones
           (ST258, ST11, ST147, ST307)
  Union  : Option C1 (~35,188 unique BioSamples; zero sequence downloads)

Features:
  - Resumable single-file SQLite cache in gitignored iuc_sampling/cache/<run_id>/
  - ENA Portal API BioProject + isolation_source + host backfill
  - Broad iuc reported status ONLY (detected_reported / not_detected_reported / indeterminate)
    No subtypes, no virulence combinations, no functional/causal claims
  - Aggregate-only outputs pushed to GitHub (NO accession-level iuc tables published!)
  - Full pure-Python statistical engine + 4 publication figures + English draft + Chinese summary
"""
import argparse
import collections
import concurrent.futures
import csv
import datetime as dt
import gzip
import hashlib
import http.client
import json
import os
import re
import sqlite3
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from stats_engine import (
    crude_2x2,
    fit_logistic_clustered,
    mantel_haenszel,
    run_self_tests as stats_self_tests,
    wilson_ci,
)
from build_c1_deliverables import create_deliverables

PW_BASE = 'https://pathogen.watch'
BIOSAMPLE_RE = re.compile(r'^SAM[END][A-Z]?\d+$')
BIOPROJECT_RE = re.compile(r'^PRJ[END][A-Z]\d+$')
PLACEHOLDER_RE = re.compile(
    r'^(?:|na|n/a|none|null|unknown|missing(?:\s*:\s*.*)?|not\s+(?:applicable|available|'
    r'collected|provided|determined|reported)(?:\s*:\s*.*)?|unspecified|'
    r'other|nd|n\.d\.|-+|_+|\?+|restricted\s+access)$',
    re.I,
)
TOP4_CLONES = ('258', '11', '147', '307')

# Curated sampling frames verified from official ENA/NCBI BioProject descriptions
CURATED_TIER1_FRAMES = {
    'PRJNA288601': 'Umbrella_HAI_PRJNA288601',
    'PRJNA962904': 'General_Clinical_Invasive',
    'PRJNA475751': 'General_Clinical_Invasive',
    'PRJNA1438095': 'General_Clinical_Invasive',
    'PRJNA674961': 'General_Clinical_Invasive',
    'PRJNA1265413': 'General_Clinical_Invasive',
    'PRJNA577535': 'AMR_CRE_Surveillance',
    'PRJNA1028672': 'AMR_CRE_Surveillance',
    'PRJNA1106484': 'AMR_CRE_Surveillance',
    'PRJNA1305037': 'AMR_CRE_Surveillance',
    'PRJNA529744': 'AMR_CRE_Surveillance',
    'PRJNA855907': 'AMR_CRE_Surveillance',
    'PRJNA797179': 'AMR_CRE_Surveillance',
    'PRJEB50614': 'AMR_CRE_Surveillance',
    'PRJNA857686': 'AMR_CRE_Surveillance',
    'PRJEB63361': 'Outbreak_Triggered_CRKP',
    'PRJNA686897': 'Outbreak_Triggered_CRKP',
    'PRJNA325243': 'Veterinary_Surveillance',
}

BENCHMARK_9_FRAMES = {
    'PRJEB10018': 'Benchmark_AMR_Quota_EuSCAPE',
    'PRJEB27342': 'Benchmark_General_OneHealth_SpARK',
    'PRJNA658369': 'Benchmark_AMR_CRE_CRACKLE2',
    'PRJNA376414': 'Benchmark_General_Clinical_Houston',
    'PRJNA1429228': 'Benchmark_AMR_CRE_INTEGRATE',
    'PRJEB48268': 'Benchmark_General_Clinical_NORKAB',
    'PRJEB27256': 'Benchmark_General_Clinical_NORKLEB',
    'PRJEB63349': 'Benchmark_AMR_CRE_COMBACTE',
    'PRJNA1369306': 'Benchmark_General_Invasive_Johannesburg',
}
BENCHMARK_9_BROAD_CLASS = {
    'PRJEB10018': 'AMR_CRE_Surveillance',
    'PRJEB27342': 'General_Clinical_Invasive',
    'PRJNA658369': 'AMR_CRE_Surveillance',
    'PRJNA376414': 'General_Clinical_Invasive',
    'PRJNA1429228': 'AMR_CRE_Surveillance',
    'PRJEB48268': 'General_Clinical_Invasive',
    'PRJEB27256': 'General_Clinical_Invasive',
    'PRJEB63349': 'AMR_CRE_Surveillance',
    'PRJNA1369306': 'General_Clinical_Invasive',
}


def strval(v):
    return '' if v is None else str(v).strip()


def clean_val(v):
    s = strval(v)
    return '' if PLACEHOLDER_RE.match(s) else s


def period_3(yr_int):
    if yr_int <= 2018:
        return 'early_le2018'
    if yr_int <= 2021:
        return 'mid_2019_2021'
    return 'late_ge2022'


def standardize_source(raw_src):
    """Conservative, transparent grouping of ENA isolation_source (never uses host)."""
    s = clean_val(raw_src).lower()
    if not s:
        return 'Missing'
    if re.search(r'\b(blood\w*|bactera?emi\w*|csf|cerebrospinal|ascit\w*|pleural|peritoneal|joint|synovial|sterile|sepsis|body\s+fluid|bile|pericard\w*)\b', s):
        return 'Bloodstream_Sterile'
    if re.search(r'\b(sputum|trache\w*|bronch\w*|bal|lung|respirat\w*|throat|nasopharyng\w*|oropharyng\w*|pharyng\w*|airway|endotracheal|pneumonia|pulmonary|pleura\w*)\b', s):
        return 'Respiratory'
    if re.search(r'\b(urin\w*|uti|bladder|midstream|kidney|renal)\b', s):
        return 'Urinary'
    if re.search(r'\b(rectal\w*|stool\w*|f[ae]c[ae]\w*|gut|intestin\w*|bowel|anal|perianal|coloniz\w*|carriage|gastro\w*|cloaca\w*|caec\w*|cec\w*)\b', s):
        return 'Rectal_Fecal_Carriage'
    if re.search(r'\b(wound\w*|abscess\w*|pus|tissue\w*|skin|ulcer\w*|burn\w*|surgical|biopsy|bone|drain\w*|exudate|lesion\w*|swab.*wound|soft\s+tissue)\b', s):
        return 'Wound_Tissue_Abscess'
    if re.search(r'\b(water|wastewater|sewage|soil|river|lake|sink|surface|environment\w*|food|meat|chicken|pork|beef|milk|dairy|poultry|pig|swine|cattle|bovine|cow|dog|canine|cat|feline|equine|horse|avian|animal|veterinary|farm|slaughter)\b', s):
        return 'Animal_Environment_Food'
    return 'Other_Clinical_Unspecified'


def walk(node):
    if isinstance(node, dict):
        yield node
        for child in node.get('children', []):
            for item in walk(child):
                yield item
    elif isinstance(node, list):
        for child in node:
            for item in walk(child):
                yield item


def node_text(node):
    return ''.join(strval(x.get('value')) for x in walk(node) if x.get('type') == 'text').strip()


def classify_broad_iuc(report):
    """Consume ONLY the explicitly labelled Aerobactin lineage/ST report row.
    Outputs broad presence/absence/indeterminate ONLY (no subtype exported to public tables).
    """
    rows = []
    for table in walk(report.get('reportAST', [])):
        if table.get('tagName') != 'table':
            continue
        trs = [n for n in walk(table) if n.get('tagName') == 'tr']
        header = [[node_text(c) for c in tr.get('children', []) if c.get('tagName') in ('td', 'th')] for tr in trs]
        if not any(c[:3] == ['Factor', 'Lineage', 'ST'] for c in header):
            continue
        rows.extend(c for c in header if c and c[0] == 'Aerobactin')
    if len(rows) != 1 or len(rows[0]) != 3:
        return 'indeterminate', 'missing_duplicate_or_unrecognized_Aerobactin_row'
    lineage, ab_st = rows[0][1], rows[0][2]
    if re.search(r'\biuc\s+(?:\d+|unknown)\b', lineage, re.I):
        return 'detected_reported', 'reported_detection_not_functional_integrity'
    if lineage == '-' and ab_st == '-':
        return 'not_detected_reported', 'explicit_dashes_in_lineage_and_ST_columns'
    return 'indeterminate', 'unrecognized_reported_call'


def count_tsv_data_rows(path):
    if not path.is_file():
        return 0
    n = 0
    with path.open('rb') as f:
        for _ in f:
            n += 1
    return max(0, n - 1)


def ena_expected_count(result_type):
    url = 'https://www.ebi.ac.uk/ena/portal/api/count?result=%s&query=tax_eq(573)' % result_type
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'KlebIucOptionC1Audit/1.0'})
            with urllib.request.urlopen(req, timeout=30) as resp:
                lines = [ln.strip() for ln in resp.read().decode('utf-8', errors='replace').splitlines() if ln.strip()]
            return int(lines[-1])
        except Exception as exc:
            if attempt == 2:
                print('[WARN] Could not fetch ENA expected count for %s: %s' % (result_type, exc), flush=True)
                return 0
            time.sleep(2 * (attempt + 1))


def _stream_ena_tsv(url, out_handle, write_header=True, timeout=240):
    req = urllib.request.Request(
        url,
        headers={'Accept-Encoding': 'gzip', 'User-Agent': 'KlebIucOptionC1Audit/1.0'},
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        enc = (resp.headers.get('Content-Encoding') or '').lower()
        stream = gzip.GzipFile(fileobj=resp) if 'gzip' in enc else resp
        first_line = True
        rows = 0
        for raw_line in stream:
            if first_line:
                first_line = False
                if write_header:
                    out_handle.write(raw_line)
                continue
            if raw_line.strip():
                out_handle.write(raw_line)
                rows += 1
    return rows


def download_ena_verified(result_type, fields, dest_path, timeout=240):
    expected = ena_expected_count(result_type)
    min_ok = int(expected * 0.99) if expected > 0 else 100000
    if dest_path.is_file():
        cached_rows = count_tsv_data_rows(dest_path)
        if cached_rows >= min_ok:
            print('[CACHE] Reusing verified %s (%d rows; expected %d)' % (dest_path.name, cached_rows, expected), flush=True)
            return
        print('[CACHE] Discarding truncated %s (%d rows < min %d; expected %d)' % (dest_path.name, cached_rows, min_ok, expected), flush=True)
        try:
            dest_path.unlink()
        except OSError:
            pass

    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest_path.with_suffix(dest_path.suffix + '.tmp')
    base_url = (
        'https://www.ebi.ac.uk/ena/portal/api/search?result=%s&query=tax_eq(573)'
        '&fields=%s&limit=0&format=tsv' % (result_type, fields)
    )
    for attempt in range(4):
        t0 = time.time()
        try:
            if attempt < 2 or result_type != 'read_run':
                with tmp.open('wb') as f:
                    rows = _stream_ena_tsv(base_url, f, write_header=True, timeout=timeout)
            else:
                # Fallback: split read_run into 3 smaller prefix streams so proxy/TCP never truncates
                rows = 0
                with tmp.open('wb') as f:
                    first_chunk = True
                    for pref in ('PRJNA*', 'PRJEB*', 'PRJDB*'):
                        q = urllib.parse.quote('tax_eq(573) AND study_accession="%s"' % pref)
                        u = 'https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=%s&fields=%s&limit=0&format=tsv' % (q, fields)
                        rows += _stream_ena_tsv(u, f, write_header=first_chunk, timeout=timeout)
                        first_chunk = False
            if rows < min_ok:
                raise ValueError('Truncated ENA %s download: got %d rows, expected >= %d (total %d)' % (result_type, rows, min_ok, expected))
            tmp.replace(dest_path)
            print('[ENA] Verified %s: %d/%d rows (%.2f MB in %.1fs)' % (
                dest_path.name, rows, expected, dest_path.stat().st_size / 1e6, time.time() - t0
            ), flush=True)
            return
        except Exception as exc:
            print('[WARN] ENA download attempt %d failed (%s): %s' % (attempt + 1, dest_path.name, exc), flush=True)
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))


def load_ena_metadata(cache_dir):
    rr_path = cache_dir / 'ena_read_run_kp573.tsv'
    sm_path = cache_dir / 'ena_sample_kp573.tsv'
    download_ena_verified(
        'read_run',
        'study_accession,sample_accession,isolation_source,host,collection_date,country',
        rr_path,
    )
    download_ena_verified(
        'sample',
        'sample_accession,isolation_source,host,collection_date,country',
        sm_path,
    )
    bs_to_proj = collections.defaultdict(set)
    bs_source = {}
    bs_host = {}
    with rr_path.open('r', encoding='utf-8', errors='replace') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            bs = strval(row.get('sample_accession'))
            if not bs:
                continue
            pr = strval(row.get('study_accession'))
            if BIOPROJECT_RE.match(pr):
                bs_to_proj[bs].add(pr)
            src = clean_val(row.get('isolation_source'))
            if src and bs not in bs_source:
                bs_source[bs] = src
            hst = clean_val(row.get('host'))
            if hst and bs not in bs_host:
                bs_host[bs] = hst
    with sm_path.open('r', encoding='utf-8', errors='replace') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            bs = strval(row.get('sample_accession'))
            if not bs:
                continue
            src = clean_val(row.get('isolation_source'))
            if src and bs not in bs_source:
                bs_source[bs] = src
            hst = clean_val(row.get('host'))
            if hst and bs not in bs_host:
                bs_host[bs] = hst
    return bs_to_proj, bs_source, bs_host


def build_c1_cohort(metadata_screen_path, bs_to_proj, bs_source, bs_host, include_benchmarks=False):
    """Deterministic, 100% outcome-blind BioSample deduplication and Option C1/C2 selection."""
    pw_total = 0
    pw_elig = 0
    raw_elig = []
    with metadata_screen_path.open('r', encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            pw_total += 1
            if row['exclusion_reason']:
                continue
            pw_elig += 1
            raw_elig.append(row)

    # Deterministic priority when deduplicating BioSamples:
    # Always-on preferred over Archive, then lexicographic uuid
    raw_elig.sort(key=lambda r: (0 if r.get('platform_project') == 'Always-on' else 1, r['uuid']))
    seen_bs = set()
    dup_dropped = 0
    universe = []
    proj_counts_map = collections.Counter()

    for row in raw_elig:
        name = strval(row['name'])
        is_bs = bool(BIOSAMPLE_RE.match(name))
        if is_bs:
            if name in seen_bs:
                dup_dropped += 1
                continue
            seen_bs.add(name)
        projs = sorted(bs_to_proj.get(name, ())) if is_bs else []
        if len(projs) == 1:
            pstat, proj = 'unique_bioproject', projs[0]
        elif len(projs) > 1:
            pstat, proj = 'multi_bioproject', 'MULTI_BIOPROJECT'
        else:
            pstat, proj = 'unmapped_in_ena', 'UNMAPPED'
        proj_counts_map[pstat] += 1
        yr = int(row['year'])
        src_raw = bs_source.get(name, '') if is_bs else ''
        hst_raw = bs_host.get(name, '') if is_bs else ''
        universe.append({
            'uuid': row['uuid'],
            'biosample': name if is_bs else ('NONBS::' + row['uuid']),
            'st': row['ST'],
            'year': yr,
            'period': period_3(yr),
            'p2': 'pre2020' if yr <= 2019 else 'ge2020',
            'country': row['country'],
            'proj_status': pstat,
            'bioproject': proj,
            'has_source': 1 if src_raw else 0,
            'has_host': 1 if hst_raw else 0,
            'source_bucket': standardize_source(src_raw),
        })

    # Identify Tier-1 multi-year source-rich BioProjects strictly from structural metrics (outcome-blind)
    by_proj = collections.defaultdict(list)
    for r in universe:
        if r['proj_status'] == 'unique_bioproject':
            by_proj[r['bioproject']].append(r)

    tier1_projects = set()
    for proj, recs in by_proj.items():
        n = len(recs)
        if n < 200:
            continue
        yrs = [r['year'] for r in recs]
        span = max(yrs) - min(yrs) + 1
        p2 = collections.Counter(r['p2'] for r in recs)
        p3 = collections.Counter(r['period'] for r in recs)
        sts = {r['st'] for r in recs}
        src_frac = sum(r['has_source'] for r in recs) / float(n)
        if span >= 4 and ((p2['pre2020'] >= 20 and p2['ge2020'] >= 20) or sum(1 for v in p3.values() if v >= 20) >= 2) and len(sts) >= 5 and src_frac >= 0.5:
            tier1_projects.add(proj)

    # Universe clonal-shift summary for Figure 1c
    top4_shift = {st: collections.Counter() for st in TOP4_CLONES}
    for r in universe:
        if r['st'] in top4_shift:
            top4_shift[r['st']][r['period']] += 1

    selected = []
    for r in universe:
        in_a = 1 if (r['proj_status'] == 'unique_bioproject' and r['bioproject'] in tier1_projects) else 0
        in_b = 1 if (r['st'] in TOP4_CLONES) else 0
        in_bm = 1 if (include_benchmarks and r['proj_status'] == 'unique_bioproject' and r['bioproject'] in BENCHMARK_9_FRAMES) else 0
        if in_a or in_b or in_bm:
            rec = dict(r)
            rec['in_layer_A'] = in_a
            rec['in_layer_B'] = in_b
            rec['in_benchmark_9'] = in_bm
            if in_a:
                rec['sampling_frame'] = CURATED_TIER1_FRAMES.get(r['bioproject'], 'Other_or_NonTier1')
                rec['broad_frame'] = rec['sampling_frame']
            elif in_bm:
                rec['sampling_frame'] = BENCHMARK_9_FRAMES[r['bioproject']]
                rec['broad_frame'] = BENCHMARK_9_BROAD_CLASS[r['bioproject']]
            else:
                rec['sampling_frame'] = 'Other_or_NonTier1'
                rec['broad_frame'] = 'Other_or_NonTier1'
            selected.append(rec)

    meta = {
        'include_benchmarks': bool(include_benchmarks),
        'benchmark_9_list': sorted(BENCHMARK_9_FRAMES.keys()) if include_benchmarks else [],
        'pw_total_uuids': pw_total,
        'pw_metadata_eligible_uuids': pw_elig,
        'pw_duplicate_biosample_dropped': dup_dropped,
        'unique_biosamples_universe': len(universe),
        'unique_bioproject_mapped_universe': proj_counts_map['unique_bioproject'],
        'multi_bioproject_universe': proj_counts_map['multi_bioproject'],
        'unmapped_in_ena_universe': proj_counts_map['unmapped_in_ena'],
        'universe_ena_source_frac': sum(r['has_source'] for r in universe) / float(len(universe)),
        'universe_ena_host_frac': sum(r['has_host'] for r in universe) / float(len(universe)),
        'tier1_projects_count': len(tier1_projects),
        'tier1_projects_list': sorted(tier1_projects),
        'universe_top4_period_counts': {k: dict(v) for k, v in top4_shift.items()},
    }
    return selected, meta


class RateLimiter(object):
    def __init__(self, rate_per_sec):
        self.interval = 1.0 / max(0.2, float(rate_per_sec))
        self.lock = threading.Lock()
        self.next_ts = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            delay = self.next_ts - now
            if delay > 0:
                time.sleep(delay)
                now = time.monotonic()
            self.next_ts = now + self.interval


_TLS = threading.local()


def _get_pw_conn(timeout=30):
    conn = getattr(_TLS, 'pw_conn', None)
    if conn is None:
        conn = http.client.HTTPSConnection('pathogen.watch', timeout=timeout)
        _TLS.pw_conn = conn
    return conn


def _reset_pw_conn():
    conn = getattr(_TLS, 'pw_conn', None)
    if conn is not None:
        try:
            conn.close()
        except Exception:
            pass
    _TLS.pw_conn = None


def fetch_json_polite(path, limiter, timeout=30):
    headers = {
        'Accept': 'application/json',
        'Accept-Encoding': 'gzip',
        'Connection': 'keep-alive',
        'User-Agent': 'KlebIucOptionC1Audit/1.0',
    }
    for attempt in range(4):
        limiter.wait()
        try:
            conn = _get_pw_conn(timeout=timeout)
            conn.request('GET', path, headers=headers)
            resp = conn.getresponse()
            body = resp.read()
            status = resp.status
            enc = (resp.getheader('Content-Encoding') or '').lower()
            retry_after = resp.getheader('Retry-After') or ''
            if status == 200:
                if 'gzip' in enc:
                    body = gzip.decompress(body)
                return json.loads(body.decode('utf-8'))
            _reset_pw_conn()
            if status not in (429, 500, 502, 503, 504) or attempt == 3:
                raise urllib.error.HTTPError(PW_BASE + path, status, resp.reason, resp.headers, None)
            wait_s = int(retry_after) if retry_after.isdigit() else min(30, 2 ** (attempt + 1))
            time.sleep(max(1, wait_s))
        except urllib.error.HTTPError:
            raise
        except Exception:
            _reset_pw_conn()
            if attempt == 3:
                raise
            time.sleep(min(20, 2 ** (attempt + 1)))


def fetch_all_reports_sqlite(selected, db_path, rate=2.5, workers=4):
    """Fetch broad iuc calls via /api/genomes/report?id=<uuid> with resumable SQLite cache."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(db_path))
    conn.execute(
        'CREATE TABLE IF NOT EXISTS reports ('
        'uuid TEXT PRIMARY KEY, report_name TEXT, status TEXT, call_reason TEXT, error TEXT, fetched_utc TEXT)'
    )
    conn.commit()

    existing = {}
    for row in conn.execute('SELECT uuid, report_name, status, call_reason, error FROM reports'):
        existing[row[0]] = {'report_name': row[1], 'status': row[2], 'call_reason': row[3], 'error': row[4]}

    todo = [r for r in selected if r['uuid'] not in existing]
    print('[FETCH] Total Option C1 records: %d | Cached: %d | Remaining: %d (rate=%.1f req/s, workers=%d)' % (
        len(selected), len(selected) - len(todo), len(todo), rate, workers
    ), flush=True)

    limiter = RateLimiter(rate)
    t_start = time.time()

    def worker(rec):
        u = rec['uuid']
        try:
            rep = fetch_json_polite('/api/genomes/report?id=' + urllib.parse.quote(u), limiter)
            status, reason = classify_broad_iuc(rep)
            rname = strval(rep.get('name'))
            return (u, rname, status, reason, '')
        except Exception as exc:
            return (u, '', 'indeterminate', 'request_or_parse_failed', type(exc).__name__ + ': ' + str(exc))

    if todo:
        batch = []
        done_n = 0
        chunk_sz = 500
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            for start_i in range(0, len(todo), chunk_sz):
                futs = [pool.submit(worker, rec) for rec in todo[start_i:start_i + chunk_sz]]
                for fut in concurrent.futures.as_completed(futs):
                    u, rname, status, reason, err = fut.result()
                    done_n += 1
                    ts = dt.datetime.now(dt.timezone.utc).isoformat()
                    batch.append((u, rname, status, reason, err, ts))
                    existing[u] = {'report_name': rname, 'status': status, 'call_reason': reason, 'error': err}
                    if len(batch) >= 50:
                        conn.executemany('INSERT OR REPLACE INTO reports VALUES (?,?,?,?,?,?)', batch)
                        conn.commit()
                        batch = []
                    if done_n % 250 == 0 or done_n == len(todo):
                        elapsed = max(0.1, time.time() - t_start)
                        spd = done_n / elapsed
                        eta_m = (len(todo) - done_n) / max(0.01, spd) / 60.0
                        print('[FETCH] %d/%d new (%.2f req/s, elapsed %.1f min, ETA %.1f min)' % (
                            done_n, len(todo), spd, elapsed / 60.0, eta_m
                        ), flush=True)
        if batch:
            conn.executemany('INSERT OR REPLACE INTO reports VALUES (?,?,?,?,?,?)', batch)
            conn.commit()
    conn.close()
    return existing


def run_details_concordance_audit(selected, db_path, n_audit=500, rate=2.0, seed='c1-details-audit-v1'):
    """Deterministic /api/genomes/details audit to verify QC, species, ST, and ENA BioProject concordance."""
    sample = sorted(
        selected,
        key=lambda r: hashlib.sha256((seed + ':' + r['uuid']).encode('utf-8')).hexdigest(),
    )[:min(n_audit, len(selected))]
    conn = sqlite3.connect(str(db_path))
    conn.execute(
        'CREATE TABLE IF NOT EXISTS details_audit ('
        'uuid TEXT PRIMARY KEY, qc_ok INTEGER, sp_ok INTEGER, st_ok INTEGER, bp_checked INTEGER, bp_ok INTEGER, error TEXT)'
    )
    conn.commit()
    cached = {row[0]: row[1:] for row in conn.execute('SELECT uuid, qc_ok, sp_ok, st_ok, bp_checked, bp_ok, error FROM details_audit')}
    todo = [r for r in sample if r['uuid'] not in cached]
    limiter = RateLimiter(rate)
    if todo:
        print('[AUDIT] Running /details concordance check on %d remaining of %d deterministic records...' % (len(todo), len(sample)), flush=True)
        for idx, rec in enumerate(todo, 1):
            u = rec['uuid']
            try:
                det = fetch_json_polite('/api/genomes/details?id=' + urllib.parse.quote(u), limiter)
                qc_ok = 1 if det.get('qc') is True else 0
                sp_ok = 1 if strval(det.get('organismId')) == '573' else 0
                st_ok = 1 if strval(det.get('mlst')) == rec['st'] else 0
                det_bp = strval(det.get('studyAccession'))
                bp_checked = 1 if (rec['proj_status'] == 'unique_bioproject' and BIOPROJECT_RE.match(det_bp)) else 0
                bp_ok = 1 if (bp_checked and det_bp == rec['bioproject']) else 0
                err = ''
            except Exception as exc:
                qc_ok = sp_ok = st_ok = bp_checked = bp_ok = 0
                err = type(exc).__name__ + ': ' + str(exc)
            conn.execute('INSERT OR REPLACE INTO details_audit VALUES (?,?,?,?,?,?,?)', (u, qc_ok, sp_ok, st_ok, bp_checked, bp_ok, err))
            cached[u] = (qc_ok, sp_ok, st_ok, bp_checked, bp_ok, err)
            if idx % 100 == 0 or idx == len(todo):
                conn.commit()
                print('[AUDIT] %d/%d done' % (idx, len(todo)), flush=True)
    conn.close()

    rows = [cached[r['uuid']] for r in sample]
    n_ok_req = sum(1 for x in rows if not x[5])
    n_bp_chk = sum(x[3] for x in rows)
    return {
        'n_audited': len(sample),
        'n_fetched_ok': n_ok_req,
        'qc_agree_frac': sum(x[0] for x in rows) / float(max(1, n_ok_req)),
        'species_agree_frac': sum(x[1] for x in rows) / float(max(1, n_ok_req)),
        'st_agree_frac': sum(x[2] for x in rows) / float(max(1, n_ok_req)),
        'bioproject_checked_n': n_bp_chk,
        'bioproject_agree_frac': sum(x[4] for x in rows) / float(max(1, n_bp_chk)),
    }


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def compute_aggregates_and_stats(records, out_dir, meta, audit_d, smoke_limit):
    """Compute strictly aggregated outputs & statistical models (ZERO strain-level tables written)."""
    classifiable = [r for r in records if r['status'] in ('detected_reported', 'not_detected_reported')]
    st_counts = collections.Counter(r['status'] for r in records)
    n_det = st_counts['detected_reported']
    n_neg = st_counts['not_detected_reported']
    n_ind = st_counts['indeterminate']
    n_tot = len(records)
    n_cls = len(classifiable)

    def summarize_group(recs):
        c = collections.Counter(r['status'] for r in recs)
        d = c['detected_reported']; g = c['not_detected_reported']; ind = c['indeterminate']
        cl = d + g
        pr, lo, hi = wilson_ci(d, cl)
        return {
            'total': len(recs), 'detected_reported': d, 'not_detected_reported': g, 'indeterminate': ind,
            'classifiable': cl, 'determinable_pct': round(100.0 * cl / float(len(recs)), 2) if recs else 0.0,
            'prop': round(pr, 6) if pr is not None else '',
            'ci_lo': round(lo, 6) if lo is not None else '',
            'ci_hi': round(hi, 6) if hi is not None else '',
        }

    # 1. Annual summary (C1_all, LayerA_Tier1, LayerB_Top4)
    yr_rows = []
    for sub_name, sub_recs in [
        ('C1_all', records),
        ('LayerA_Tier1', [r for r in records if r['in_layer_A']]),
        ('LayerB_Top4', [r for r in records if r['in_layer_B']]),
    ]:
        by_y = collections.defaultdict(list)
        for r in sub_recs:
            by_y[r['year']].append(r)
        for y in sorted(by_y):
            row = {'subset': sub_name, 'year': y}
            row.update(summarize_group(by_y[y]))
            yr_rows.append(row)
    write_tsv(out_dir / 'by_year_summary.tsv', yr_rows,
              ['subset', 'year', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 2. Sampling frame x period summary (Layer A Tier-1 projects)
    fp_rows = []
    by_fp = collections.defaultdict(list)
    for r in records:
        if r['in_layer_A']:
            by_fp[(r['sampling_frame'], r['period'])].append(r)
            by_fp[(r['sampling_frame'], 'ALL')].append(r)
    for (fr, per) in sorted(by_fp):
        row = {'sampling_frame': fr, 'period': per}
        row.update(summarize_group(by_fp[(fr, per)]))
        fp_rows.append(row)
    write_tsv(out_dir / 'by_frame_period_summary.tsv', fp_rows,
              ['sampling_frame', 'period', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 3. Standardized ENA specimen source summary
    src_rows = []
    for sub_name, sub_recs in [('C1_all', records), ('LayerA_Tier1', [r for r in records if r['in_layer_A']]), ('LayerB_Top4', [r for r in records if r['in_layer_B']])]:
        by_s = collections.defaultdict(list)
        for r in sub_recs:
            by_s[r['source_bucket']].append(r)
        for sb in sorted(by_s):
            row = {'subset': sub_name, 'source_bucket': sb}
            row.update(summarize_group(by_s[sb]))
            src_rows.append(row)
    write_tsv(out_dir / 'by_source_summary.tsv', src_rows,
              ['subset', 'source_bucket', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 4. Tier-1 BioProject aggregate summary (NO accession lists, NO rare-strain cross-tabs)
    t1_rows = []
    by_t1 = collections.defaultdict(list)
    for r in records:
        if r['in_layer_A']:
            by_t1[r['bioproject']].append(r)
    for bp in sorted(by_t1):
        recs = by_t1[bp]
        row = {
            'BioProject': bp,
            'sampling_frame': CURATED_TIER1_FRAMES.get(bp, 'Other'),
            'n_distinct_STs': len({r['st'] for r in recs}),
            'min_year': min(r['year'] for r in recs),
            'max_year': max(r['year'] for r in recs),
            'ena_source_valid_pct': round(100.0 * sum(r['has_source'] for r in recs) / float(len(recs)), 1),
        }
        row.update(summarize_group(recs))
        t1_rows.append(row)
    t1_rows.sort(key=lambda x: -x['total'])
    write_tsv(out_dir / 'tier1_bioproject_summary.tsv', t1_rows,
              ['BioProject', 'sampling_frame', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi', 'n_distinct_STs', 'min_year', 'max_year', 'ena_source_valid_pct'])

    # 4b. Landmark 9 Benchmark Cohorts summary (populated when --include-benchmarks is enabled)
    bm_rows = []
    by_bm = collections.defaultdict(list)
    for r in records:
        if r.get('in_benchmark_9'):
            by_bm[r['bioproject']].append(r)
    for bp in sorted(by_bm):
        recs = by_bm[bp]
        row = {
            'BioProject': bp,
            'benchmark_label': BENCHMARK_9_FRAMES.get(bp, bp),
            'broad_frame': BENCHMARK_9_BROAD_CLASS.get(bp, 'Other'),
            'n_distinct_STs': len({r['st'] for r in recs}),
            'n_countries': len({r['country'] for r in recs}),
            'min_year': min(r['year'] for r in recs),
            'max_year': max(r['year'] for r in recs),
            'ena_source_valid_pct': round(100.0 * sum(r['has_source'] for r in recs) / float(len(recs)), 1),
        }
        row.update(summarize_group(recs))
        bm_rows.append(row)
    bm_rows.sort(key=lambda x: -x['total'])
    if bm_rows:
        write_tsv(out_dir / 'benchmark_9cohorts_summary.tsv', bm_rows,
                  ['BioProject', 'benchmark_label', 'broad_frame', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi', 'n_distinct_STs', 'n_countries', 'min_year', 'max_year', 'ena_source_valid_pct'])

    # 5. BioProject x ST aggregate support & overlap (WITHOUT geographic/host rare-strain details!)
    by_bs_st = collections.defaultdict(list)
    for r in records:
        if r['proj_status'] == 'unique_bioproject':
            by_bs_st[(r['bioproject'], r['st'])].append(r)

    support_rows = []
    mixed_n = 0
    mixed_yc = 0
    mixed_pc = 0
    mixed_pcs = 0
    for (bp, st), recs in sorted(by_bs_st.items()):
        sg = summarize_group(recs)
        pos = [r for r in recs if r['status'] == 'detected_reported']
        neg = [r for r in recs if r['status'] == 'not_detected_reported']
        yc_shared = len({(r['year'], r['country']) for r in pos} & {(r['year'], r['country']) for r in neg})
        pc_shared = len({(r['period'], r['country']) for r in pos} & {(r['period'], r['country']) for r in neg})
        pcs_shared = len(
            {(r['period'], r['country'], r['source_bucket']) for r in pos if r['has_source']}
            & {(r['period'], r['country'], r['source_bucket']) for r in neg if r['has_source']}
        )
        p_counts = collections.Counter(r['period'] for r in recs if r['status'] != 'indeterminate')
        both_early_late = 1 if (p_counts['early_le2018'] > 0 and p_counts['late_ge2022'] > 0) else 0
        if pos and neg:
            mixed_n += 1
            if yc_shared > 0: mixed_yc += 1
            if pc_shared > 0: mixed_pc += 1
            if pcs_shared > 0: mixed_pcs += 1
        support_rows.append({
            'BioProject': bp, 'ST': 'ST' + st,
            'total': sg['total'], 'detected_reported': sg['detected_reported'],
            'not_detected_reported': sg['not_detected_reported'], 'indeterminate': sg['indeterminate'],
            'determinable_pct': sg['determinable_pct'],
            'shared_year_country_cells': yc_shared,
            'shared_period_country_cells': pc_shared,
            'shared_period_country_source_cells': pcs_shared,
            'has_both_early_and_late_classifiable': both_early_late,
            'source_missing_n': sum(1 - r['has_source'] for r in recs),
        })
    write_tsv(out_dir / 'BioProject_ST_aggregate_support.tsv', support_rows,
              ['BioProject', 'ST', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'determinable_pct',
               'shared_year_country_cells', 'shared_period_country_cells', 'shared_period_country_source_cells',
               'has_both_early_and_late_classifiable', 'source_missing_n'])

    # 6. Top 4 Clones period table
    cp_rows = []
    for st in TOP4_CLONES:
        srecs = [r for r in records if r['st'] == st]
        for per in ('early_le2018', 'mid_2019_2021', 'late_ge2022', 'ALL'):
            sub = srecs if per == 'ALL' else [r for r in srecs if r['period'] == per]
            row = {'ST': 'ST' + st, 'period': per}
            row.update(summarize_group(sub))
            cp_rows.append(row)
    write_tsv(out_dir / 'top4_clones_by_period.tsv', cp_rows,
              ['ST', 'period', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 7. Core Statistical Models: Crude vs ST-adjusted vs BioProject x ST vs BioProject x ST x Source vs Leave-PRJNA288601-Out vs Clustered Logit
    def eval_contrast(recs, exp_period, ref_period, strata_fn=None):
        sub = [r for r in recs if r['status'] in ('detected_reported', 'not_detected_reported') and r['period'] in (exp_period, ref_period)]
        if strata_fn is None:
            a = sum(1 for r in sub if r['period'] == exp_period and r['status'] == 'detected_reported')
            b = sum(1 for r in sub if r['period'] == exp_period and r['status'] == 'not_detected_reported')
            c = sum(1 for r in sub if r['period'] == ref_period and r['status'] == 'detected_reported')
            d = sum(1 for r in sub if r['period'] == ref_period and r['status'] == 'not_detected_reported')
            res = crude_2x2(a, b, c, d)
            return {
                'n_analyzed': a + b + c + d, 'both_arm_strata': '', 'informative_strata': '',
                'or': res['or'], 'or_lo': res['or_lo'], 'or_hi': res['or_hi'],
                'ard': res['ard'], 'ard_lo': res['ard_lo'], 'ard_hi': res['ard_hi'],
                'p_value': res['p_value'],
            }
        groups = collections.defaultdict(lambda: [0, 0, 0, 0])
        for r in sub:
            k = strata_fn(r)
            if k is None:
                continue
            idx = (0 if r['status'] == 'detected_reported' else 1) if r['period'] == exp_period else (2 if r['status'] == 'detected_reported' else 3)
            groups[k][idx] += 1
        mh = mantel_haenszel(groups.values())
        return {
            'n_analyzed': mh['n_in_both_arm_strata'],
            'both_arm_strata': mh['both_arm_strata'],
            'informative_strata': mh['informative_strata'],
            'or': mh['mh_or'], 'or_lo': mh['mh_or_lo'], 'or_hi': mh['mh_or_hi'],
            'ard': mh['mh_ard'], 'ard_lo': mh['mh_ard_lo'], 'ard_hi': mh['mh_ard_hi'],
            'p_value': mh['cmh_p_value'],
        }

    model_rows = []
    for contrast_name, exp_p, ref_p in [
        ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
        ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
    ]:
        specs = [
            ('Crude_Pooled_C1', records, None),
            ('MH_Stratified_ST', records, lambda r: r['st']),
            ('MH_Stratified_BioProject', records, lambda r: r['bioproject'] if r['proj_status'] == 'unique_bioproject' else None),
            ('MH_Stratified_BioProject_x_ST', records, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('MH_Stratified_BioProject_x_ST_x_Source', [r for r in records if r['has_source']], lambda r: (r['bioproject'], r['st'], r['source_bucket']) if r['proj_status'] == 'unique_bioproject' else None),
            ('MH_BioProject_x_ST_LeaveOut_PRJNA288601', [r for r in records if r['bioproject'] != 'PRJNA288601'], lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Crude_General_Clinical_Tier1', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'General_Clinical_Invasive'], None),
            ('MH_General_Clinical_Tier1_BP_x_ST', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'General_Clinical_Invasive'], lambda r: (r['bioproject'], r['st'])),
            ('Crude_AMR_CRE_Tier1', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'AMR_CRE_Surveillance'], None),
            ('MH_AMR_CRE_Tier1_BP_x_ST', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'AMR_CRE_Surveillance'], lambda r: (r['bioproject'], r['st'])),
        ]
        if meta.get('include_benchmarks'):
            specs.extend([
                ('Crude_General_Tier1_Plus_Benchmarks', [r for r in records if (r['in_layer_A'] or r.get('in_benchmark_9')) and r.get('broad_frame') == 'General_Clinical_Invasive'], None),
                ('MH_General_Tier1_Plus_Benchmarks_ST', [r for r in records if (r['in_layer_A'] or r.get('in_benchmark_9')) and r.get('broad_frame') == 'General_Clinical_Invasive'], lambda r: r['st']),
                ('Crude_AMR_Tier1_Plus_Benchmarks', [r for r in records if (r['in_layer_A'] or r.get('in_benchmark_9')) and r.get('broad_frame') == 'AMR_CRE_Surveillance'], None),
                ('MH_AMR_Tier1_Plus_Benchmarks_ST', [r for r in records if (r['in_layer_A'] or r.get('in_benchmark_9')) and r.get('broad_frame') == 'AMR_CRE_Surveillance'], lambda r: r['st']),
            ])
        for m_name, m_recs, s_fn in specs:
            rdict = eval_contrast(m_recs, exp_p, ref_p, s_fn)
            row = {'model': m_name, 'contrast': contrast_name}
            row.update(rdict)
            model_rows.append(row)

    # Clustered multivariable logistic regression (BioProject-clustered sandwich SEs)
    # Features: intercept + period dummies (mid, late) + top-12 ST dummies + sampling frame dummies
    cl_recs = [r for r in classifiable if r['proj_status'] == 'unique_bioproject']
    if len(cl_recs) >= 30:
        top_sts = [k for k, _ in collections.Counter(r['st'] for r in cl_recs).most_common(12)]
        frames = ['General_Clinical_Invasive', 'AMR_CRE_Surveillance', 'Umbrella_HAI_PRJNA288601']
        col_names = ['intercept', 'mid_2019_2021', 'late_ge2022'] + ['ST_' + s for s in top_sts] + ['Frame_' + fr for fr in frames]
        X, y, cls_ids = [], [], []
        for r in cl_recs:
            row_x = [1.0, 1.0 if r['period'] == 'mid_2019_2021' else 0.0, 1.0 if r['period'] == 'late_ge2022' else 0.0]
            row_x.extend(1.0 if r['st'] == s else 0.0 for s in top_sts)
            row_x.extend(1.0 if r['sampling_frame'] == fr else 0.0 for fr in frames)
            X.append(row_x)
            y.append(1 if r['status'] == 'detected_reported' else 0)
            cls_ids.append(r['bioproject'])
        fit = fit_logistic_clustered(X, y, cls_ids, col_names)
        for c_key, cname in [('late_ge2022', 'late_ge2022_vs_early_le2018'), ('mid_2019_2021', 'mid_2019_2021_vs_early_le2018')]:
            pr = fit.get('params', {}).get(c_key, {})
            model_rows.append({
                'model': 'Clustered_Logit_BioProject_ST_Adjusted',
                'contrast': cname,
                'n_analyzed': fit.get('n', 0),
                'both_arm_strata': fit.get('n_clusters', 0),
                'informative_strata': '',
                'or': pr.get('or'), 'or_lo': pr.get('or_lo'), 'or_hi': pr.get('or_hi'),
                'ard': '', 'ard_lo': '', 'ard_hi': '',
                'p_value': pr.get('p_cluster'),
            })
    write_tsv(out_dir / 'temporal_model_comparison.tsv', model_rows,
              ['model', 'contrast', 'n_analyzed', 'both_arm_strata', 'informative_strata', 'or', 'or_lo', 'or_hi', 'ard', 'ard_lo', 'ard_hi', 'p_value'])

    # 8. Within-Clone Temporal Models for ST258, ST11, ST147, ST307
    clone_model_rows = []
    for st in TOP4_CLONES:
        srecs = [r for r in records if r['st'] == st]
        for contrast_name, exp_p, ref_p in [
            ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
            ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
        ]:
            for est_name, s_fn in [
                ('Crude', None),
                ('MH_by_BioProject', lambda r: r['bioproject'] if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_by_BioProject_x_Source', lambda r: (r['bioproject'], r['source_bucket']) if (r['proj_status'] == 'unique_bioproject' and r['has_source']) else None),
            ]:
                rd = eval_contrast(srecs, exp_p, ref_p, s_fn)
                row = {'ST': 'ST' + st, 'contrast': contrast_name, 'estimator': est_name}
                row.update(rd)
                clone_model_rows.append(row)
    write_tsv(out_dir / 'top4_clones_temporal_models.tsv', clone_model_rows,
              ['ST', 'contrast', 'estimator', 'n_analyzed', 'both_arm_strata', 'informative_strata', 'or', 'or_lo', 'or_hi', 'ard', 'ard_lo', 'ard_hi', 'p_value'])

    # Save JSON summaries
    stats_summary = {
        'common_support': {
            'total_bioproject_st_strata': len(support_rows),
            'mixed_status_strata': mixed_n,
            'mixed_with_shared_year_country': mixed_yc,
            'mixed_with_shared_period_country': mixed_pc,
            'mixed_with_shared_period_country_source': mixed_pcs,
        },
        'indeterminate_bounds': {
            'primary_prop': n_det / float(n_cls) if n_cls else 0.0,
            'lower_bound_prop': n_det / float(n_tot) if n_tot else 0.0,
            'upper_bound_prop': (n_det + n_ind) / float(n_tot) if n_tot else 0.0,
            'indeterminate_n': n_ind,
            'indeterminate_pct': round(100.0 * n_ind / float(max(1, n_tot)), 3),
        },
    }
    (out_dir / 'statistical_summary.json').write_text(json.dumps(stats_summary, indent=2), encoding='utf-8')

    manifest = dict(meta)
    manifest.update({
        'completed_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
        'smoke_test_limit': smoke_limit,
        'c1_selected_total': n_tot,
        'c1_classifiable_total': n_cls,
        'c1_status_counts': dict(st_counts),
        'c1_layer_A_total': sum(r['in_layer_A'] for r in records),
        'c1_layer_B_total': sum(r['in_layer_B'] for r in records),
        'c1_both_layers_total': sum(1 for r in records if r['in_layer_A'] and r['in_layer_B']),
        'c2_benchmark_9_total': sum(r.get('in_benchmark_9', 0) for r in records),
        'c1_ena_source_frac': sum(r['has_source'] for r in records) / float(max(1, n_tot)),
        'c1_ena_host_frac': sum(r['has_host'] for r in records) / float(max(1, n_tot)),
        'details_concordance_audit': audit_d,
        'privacy_and_scope_guard': 'Aggregate-only public outputs; no accession-level iuc tables, no iuc subtypes, no virulence combinations, no functional predictions.',
    })
    (out_dir / 'run_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    return manifest, stats_summary


def git_publish_results(out_dir, run_id):
    repo = Path(subprocess.check_output(['git', 'rev-parse', '--show-toplevel'], cwd=str(HERE), universal_newlines=True).strip())
    if subprocess.check_output(['git', 'diff', '--cached', '--name-only'], cwd=str(repo), universal_newlines=True).strip():
        raise RuntimeError('Existing staged files detected; refusing to commit unrelated changes.')
    rel = out_dir.relative_to(repo).as_posix()
    subprocess.run(['git', 'add', '--', rel], cwd=str(repo), check=True)
    staged = subprocess.check_output(['git', 'diff', '--cached', '--name-only'], cwd=str(repo), universal_newlines=True).splitlines()
    if any(not p.startswith(rel + '/') for p in staged):
        raise RuntimeError('Unexpected staged path; refusing commit.')
    # Double-check NO cache or strain-level files accidentally staged
    for p in staged:
        if 'cache' in p or 'sqlite' in p or 'records.tsv' in p:
            raise RuntimeError('Safety guard blocked staging of cache/strain-level file: ' + p)
    if staged:
        subprocess.run(['git', 'commit', '-m', 'Add Option C1 dual-path iuc study results ' + run_id, '--', rel], cwd=str(repo), check=True)
    push_env = os.environ.copy()
    for k in ('GIT_ASKPASS', 'VSCODE_GIT_ASKPASS_MAIN', 'VSCODE_GIT_IPC_HANDLE'):
        push_env.pop(k, None)
    push_env['GIT_TERMINAL_PROMPT'] = '0'
    subprocess.run(['git', 'pull', '--rebase', 'origin', 'main'], cwd=str(repo), env=push_env, check=True)
    subprocess.run(['git', 'push', 'origin', 'HEAD'], cwd=str(repo), env=push_env, check=True)
    print('[GIT] Published aggregate Option C1 results and deliverables to origin/HEAD.', flush=True)


def run_self_check():
    fixture = lambda lin, st: {'reportAST': [{'tagName': 'table', 'children': [
        {'tagName': 'tr', 'children': [{'tagName': 'th', 'children': [{'type': 'text', 'value': v}]} for v in ['Factor', 'Lineage', 'ST']]},
        {'tagName': 'tr', 'children': [{'tagName': 'td', 'children': [{'type': 'text', 'value': v}]} for v in ['Aerobactin', lin, st]]},
    ]}]}
    assert classify_broad_iuc(fixture('iuc 1', '1'))[0] == 'detected_reported'
    assert classify_broad_iuc(fixture('iuc 3 (incomplete)', '3'))[0] == 'detected_reported'
    assert classify_broad_iuc(fixture('iuc unknown', '-'))[0] == 'detected_reported'
    assert classify_broad_iuc(fixture('-', '-'))[0] == 'not_detected_reported'
    assert classify_broad_iuc(fixture('-', ''))[0] == 'indeterminate'
    assert classify_broad_iuc({})[0] == 'indeterminate'
    assert standardize_source('missing') == 'Missing'
    assert standardize_source('missing: third party data') == 'Missing'
    assert standardize_source('Blood culture') == 'Bloodstream_Sterile'
    assert standardize_source('urine') == 'Urinary'
    assert standardize_source('urinary tract') == 'Urinary'
    assert standardize_source('tracheal aspirate') == 'Respiratory'
    assert standardize_source('feces') == 'Rectal_Fecal_Carriage'
    assert standardize_source('rectal swab') == 'Rectal_Fecal_Carriage'
    msg = stats_self_tests()
    print('PASS: Option C1 parser, source standardization, and statistical engine verified.')
    print('  ' + msg)


def main():
    ap = argparse.ArgumentParser(description='One-stop Option C1 Dual-Path K. pneumoniae iuc pipeline.')
    ap.add_argument('--run-id', default='c1_dualpath_v1')
    ap.add_argument('--cache-id', default='', help='Optional existing cache folder name to reuse ENA/SQLite cache (defaults to --run-id)')
    ap.add_argument('--include-benchmarks', action='store_true', help='Expand Option C1 to Option C2 by adding 9 landmark benchmark cohorts (+6,676 unique BioSamples)')
    ap.add_argument('--rate', type=float, default=3.0, help='Pathogenwatch API requests/sec (default 3.0)')
    ap.add_argument('--workers', type=int, default=16, help='Concurrent Keep-Alive worker threads (default 16)')
    ap.add_argument('--details-audit-n', type=int, default=500, help='Deterministic /details concordance audit size')
    ap.add_argument('--smoke-test', type=int, default=0, help='Optional limit for fast end-to-end test (0 = full 35,188)')
    ap.add_argument('--git-publish', action='store_true', help='Auto-commit and push aggregate results to origin/HEAD')
    ap.add_argument('--self-check', action='store_true')
    args = ap.parse_args()

    if args.self_check:
        run_self_check()
        return

    if not re.fullmatch(r'[A-Za-z0-9_-]+', args.run_id):
        ap.error('Invalid --run-id')

    iuc_root = HERE.parent
    pw_screen = iuc_root / 'results' / 'pw_iuc_pilot_v1' / 'metadata_screen.tsv'
    if not pw_screen.is_file():
        raise FileNotFoundError('Required metadata_screen.tsv not found at ' + str(pw_screen))

    cache_name = args.cache_id or args.run_id
    if not re.fullmatch(r'[A-Za-z0-9_-]+', cache_name):
        ap.error('Invalid --cache-id')
    cache_dir = iuc_root / 'cache' / cache_name
    out_dir = iuc_root / 'results' / args.run_id
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    print('=== OPTION %s DUAL-PATH STUDY PIPELINE: %s (cache=%s) ===' % (
        'C2 (+9 BENCHMARKS)' if args.include_benchmarks else 'C1', args.run_id, cache_name
    ), flush=True)
    bs_to_proj, bs_source, bs_host = load_ena_metadata(cache_dir)
    selected, meta = build_c1_cohort(pw_screen, bs_to_proj, bs_source, bs_host, include_benchmarks=args.include_benchmarks)
    print('[COHORT] Universe=%d unique BioSamples | Tier1=%d projects | Option C1 selected=%d' % (
        meta['unique_biosamples_universe'], meta['tier1_projects_count'], len(selected)
    ), flush=True)
    if meta['tier1_projects_count'] < 15:
        raise RuntimeError(
            'Refusing to run on incomplete ENA BioProject map: found only %d Tier-1 projects (expected >=15, full=18). '
            'Check ENA download logs.' % meta['tier1_projects_count']
        )

    if args.smoke_test > 0:
        # Deterministic outcome-blind subsample across strata for quick pipeline verification
        selected = sorted(
            selected,
            key=lambda r: hashlib.sha256(('smoke:' + r['uuid']).encode('utf-8')).hexdigest(),
        )[:args.smoke_test]
        print('[SMOKE] Subsampled to %d deterministic records.' % len(selected), flush=True)

    db_path = cache_dir / 'report_cache.sqlite'
    rep_map = fetch_all_reports_sqlite(selected, db_path, rate=args.rate, workers=args.workers)

    audit_n = min(args.details_audit_n, 10 if args.smoke_test > 0 else args.details_audit_n)
    audit_d = run_details_concordance_audit(selected, db_path, n_audit=audit_n, rate=min(args.rate, 2.0))

    enriched = []
    for r in selected:
        rep = rep_map.get(r['uuid'], {'status': 'indeterminate', 'call_reason': 'missing_from_cache'})
        rec = dict(r)
        rec['status'] = rep['status']
        rec['call_reason'] = rep['call_reason']
        enriched.append(rec)

    print('[STATS] Computing aggregate tables, Mantel-Haenszel & BioProject-clustered models...', flush=True)
    manifest, stats_summary = compute_aggregates_and_stats(enriched, out_dir, meta, audit_d, args.smoke_test)

    print('[DELIVERABLES] Building figures, English draft, Chinese summary & HTML report...', flush=True)
    deliv = create_deliverables(out_dir)
    print('[DONE] Deliverables:', json.dumps(deliv), flush=True)

    if args.git_publish:
        git_publish_results(out_dir, args.run_id)


if __name__ == '__main__':
    main()
