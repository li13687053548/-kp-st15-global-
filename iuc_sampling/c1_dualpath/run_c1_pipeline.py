#!/usr/bin/env python3
"""One-stop Option C1 Dual-Path Public K. pneumoniae iuc Study Pipeline (Python >=3.6).

Methodological Scope (Post-Audit v2 — aligned with dual independent pre-submission reviews):
  Layer A: 18 Tier-1 multi-year source-rich public BioProjects (n >= 200, span >= 4y,
           >= 2 periods with >= 20 each, >= 5 STs, ENA non-placeholder isolation_source >= 50%)
  Layer B: Full deduplicated global census of Top 4 dominant hospital clones
           (ST258, ST11, ST147, ST307)
  Union  : Option C1 (35,188 unique BioSamples; zero sequence downloads)

Key Statistical & Audit Guarantees:
  - Resumable SQLite cache in gitignored iuc_sampling/cache/<cache_id>/
  - Verified sampling-frame taxonomy (separates umbrella CDC HAI-Seq, ARCH carriage,
    EDS-HAT hospital HAI, unverified-protocol BSI/clinical cohorts, AMR/CRE, outbreak, veterinary)
  - Multi-category, order-independent specimen-source standardization separating host/setting-only
    strings and ambiguous multi-site strings from anatomical sites (anatomical site != infection)
  - Sato (1989) / Greenland-Robins (1985) sparse-data-consistent MH RD variance & 95% CI,
    separate p_CMH and p_RD_Sato, same-support crude contrasts, fixed-N directly standardized RD,
    BioProject-cluster bootstrap with effective cluster count G_eff, and Leave-One-Project-Out (LOPO)
  - Explicit separation of temporal exposure common-support vs outcome-coexistence diagnostics
  - Aggregate-only public outputs pushed to GitHub (NO accession-level iuc tables, NO subtypes,
    NO virulence combinations, NO functional/causal claims)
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
    cluster_bootstrap_mh,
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

# Audited sampling frames based on official ENA/NCBI BioProject descriptions and published protocols.
# Cohorts without verified original-paper inclusion criteria are explicitly labeled *_Unverified.
CURATED_TIER1_FRAMES = {
    'PRJNA288601': 'Umbrella_HAI_PRJNA288601',
    'PRJNA962904': 'Carriage_Surveillance_ARCH',
    'PRJNA475751': 'Hospital_HAI_Surveillance_EDSHAT',
    'PRJNA1438095': 'Unverified_BSI_PRJNA1438095',
    'PRJNA674961': 'Hospital_Clinical_Unverified',
    'PRJNA1265413': 'Invasive_Clinical_Surveillance',
    'PRJNA577535': 'AMR_CRE_Surveillance',
    'PRJNA1028672': 'AMR_CRE_Surveillance',
    'PRJNA1106484': 'AMR_CRE_Surveillance',
    'PRJNA1305037': 'AMR_CRE_Surveillance',
    'PRJNA529744': 'AMR_CRE_Surveillance',
    'PRJNA855907': 'AMR_CRE_Surveillance',
    'PRJNA797179': 'AMR_CRE_Surveillance',
    'PRJEB50614': 'AMR_CRE_Surveillance',
    'PRJNA857686': 'Public_Health_HAI_Unverified',
    'PRJEB63361': 'Outbreak_Triggered_CRKP',
    'PRJNA686897': 'Outbreak_Triggered_CRKP',
    'PRJNA325243': 'Veterinary_Surveillance',
}

# Benchmark 9 cohorts (Option C2 — single-period external reference benchmarks only;
# 0/9 span both <=2018 and >=2022, and 3,411 BioSamples overlap C1 Layer B).
BENCHMARK_9_FRAMES = {
    'PRJEB10018': 'Benchmark_AMR_Quota_EuSCAPE',
    'PRJEB27342': 'Benchmark_OneHealth_SpARK',
    'PRJNA658369': 'Benchmark_AMR_CRE_CRACKLE2',
    'PRJNA376414': 'Benchmark_ESBL_Clinical_Houston',
    'PRJNA1429228': 'Benchmark_AMR_CRE_INTEGRATE',
    'PRJEB48268': 'Benchmark_Unselected_Clinical_NORKAB',
    'PRJEB27256': 'Benchmark_Unselected_Clinical_NORKLEB',
    'PRJEB63349': 'Benchmark_AMR_CRE_COMBACTE',
    'PRJNA1369306': 'Benchmark_Invasive_Clinical_Johannesburg',
}
BENCHMARK_9_BROAD_CLASS = {
    'PRJEB10018': 'AMR_CRE_Surveillance',
    'PRJEB27342': 'OneHealth_Mixed_SpARK',
    'PRJNA658369': 'AMR_CRE_Surveillance',
    'PRJNA376414': 'ESBL_Selected_Clinical',
    'PRJNA1429228': 'AMR_CRE_Surveillance',
    'PRJEB48268': 'Unselected_Clinical_Invasive',
    'PRJEB27256': 'Unselected_Clinical_Invasive',
    'PRJEB63349': 'AMR_CRE_Surveillance',
    'PRJNA1369306': 'Unselected_Clinical_Invasive',
}

NON_ANATOMICAL_EXACT_RE = re.compile(
    r'^(?:human|homo|homo\s+sapiens|patient|inpatient|outpatient|hospital|clinic|laboratory|'
    r'lab|physical|lisbon|human\s+body\s+sites\s+or\s+biosamples|human\s+clinical|homo\s+sapiens\s+clinical|'
    r'clinical|clinical\s+isolate|clinical\s+sample|clinical\s+material|clinical\s+specimen|isolate|sample)$',
    re.I,
)
NON_HUMAN_HOST_RE = re.compile(
    r'\b(dog|canis|canine|cat|felis|feline|cow|bos|bovine|cattle|pig|sus|porcine|swine|'
    r'chicken|gallus|poultry|turkey|avian|bird|horse|equus|equine|sheep|ovine|goat|caprine|'
    r'mouse|mus|rat|rattus|fish|shellfish|bivalve|mussel|oyster|animal|veterinary|environment\w*|water|soil|wastewater|food|meat|milk)\b',
    re.I,
)
ANIMAL_ENV_FOOD_SRC_RE = re.compile(
    r'\b(water|wastewater|sewage|soil|river|lake|sink|drainage\s+water|surface|environment\w*|'
    r'food|meat|chicken|pork|beef|milk|dairy|poultry|pig|swine|cattle|bovine|cow|dog|canine|'
    r'cat|feline|equine|horse|avian|animal|veterinary|farm|slaughter|seawater|bivalve|shellfish)\b',
    re.I,
)
ANATOMICAL_PATTERNS = (
    (
        'Bloodstream_Sterile',
        re.compile(
            r'(?<!non-)\bsterile\b|\b(bactera?emi\w*|csf|cerebrospinal|ascit\w*|pleural\s+fluid|'
            r'peritoneal|joint|synovial|sepsis|body\s+fluid|bile|pericard\w*|bloodstream|blood\s+culture|blood)\b',
            re.I,
        ),
    ),
    (
        'Respiratory',
        re.compile(
            r'\b(sputum|trache\w*|bronch\w*|balf?|lung|respirat\w*|resp|throat|nasopharyng\w*|'
            r'oropharyng\w*|pharyng\w*|airway|endotracheal|pneumonia|pulmonary)\b',
            re.I,
        ),
    ),
    (
        'Urinary',
        re.compile(r'\b(urin\w*|uti|bladder|midstream|kidney|renal)\b', re.I),
    ),
    (
        'Rectal_Fecal_Carriage',
        re.compile(
            r'\b(rectal\w*|rectum|stool\w*|fa?ec(?:al|es)\w*|gut|intestin\w*|bowel|anal|perianal|'
            r'coloni[sz]\w*|carriage|gastro\w*|cloaca\w*|ca?ec(?:al|um)\w*)\b',
            re.I,
        ),
    ),
    (
        'Wound_Tissue_Abscess',
        re.compile(
            r'\b(wound\w*|abscess\w*|pus|tissue\w*|skin|ulcer\w*|burn\w*|surgical|biopsy|bone|'
            r'drain\w*|exudate|lesion\w*|soft\s+tissue)\b',
            re.I,
        ),
    ),
)
ANATOMICAL_BUCKETS = frozenset(k for k, _ in ANATOMICAL_PATTERNS) | frozenset(['Animal_Environment_Food'])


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


def standardize_source(raw_src, raw_host=''):
    """Transparent, order-independent standardization of ENA isolation_source.

    Separates:
      - Missing (placeholder/blank)
      - Unspecified_Host_Or_Setting (host-only or facility-only strings like 'human', 'hospital')
      - Animal_Environment_Food (environmental/food/animal source or explicitly non-human host)
      - 5 human anatomical specimen categories (Bloodstream_Sterile, Respiratory, Urinary,
        Rectal_Fecal_Carriage, Wound_Tissue_Abscess) — note: anatomical site != clinical infection
      - Ambiguous_Or_MultiSite (strings matching >=2 distinct categories or mixed human/env)
      - Unspecified_Clinical_Or_Other (generic clinical terms such as 'swab', 'non-sterile swab')
    """
    s = clean_val(raw_src).lower()
    h = clean_val(raw_host).lower()
    if not s:
        return 'Missing'

    # Handle explicit non-anatomical host/setting/generic labels before site matching
    if NON_ANATOMICAL_EXACT_RE.match(s):
        if 'clinical' in s or s in ('isolate', 'sample'):
            return 'Unspecified_Clinical_Or_Other'
        return 'Unspecified_Host_Or_Setting'

    # Check non-human host or environmental/animal/food source
    is_non_human_host = bool(h and not re.search(r'\b(homo\s+sapiens|human)\b', h, re.I) and NON_HUMAN_HOST_RE.search(h))
    has_env_animal = bool(ANIMAL_ENV_FOOD_SRC_RE.search(s))
    if has_env_animal:
        # Mixed human-patient + environmental strings (e.g., "patient or hospital wastewater site")
        if re.search(r'\b(patient|inpatient|human|clinical)\b', s) and re.search(r'\bor\b|/', s):
            return 'Ambiguous_Or_MultiSite'
        return 'Animal_Environment_Food'
    if is_non_human_host:
        return 'Animal_Environment_Food'

    # Exclude 'bloody stool' from matching Bloodstream_Sterile
    s_for_match = re.sub(r'\bbloody\s+stool\b', 'stool', s)
    matched = []
    for bucket, pat in ANATOMICAL_PATTERNS:
        if pat.search(s_for_match):
            matched.append(bucket)

    if len(matched) == 1:
        return matched[0]
    if len(matched) > 1:
        return 'Ambiguous_Or_MultiSite'
    return 'Unspecified_Clinical_Or_Other'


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
            req = urllib.request.Request(url, headers={'User-Agent': 'KlebIucOptionC1Audit/2.0'})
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
        headers={'Accept-Encoding': 'gzip', 'User-Agent': 'KlebIucOptionC1Audit/2.0'},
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


def download_ena_verified(result_type, fields, dest_path, timeout=240, offline_cache_only=False):
    if offline_cache_only:
        if not dest_path.is_file():
            raise FileNotFoundError('Offline mode requested but missing cache file: ' + str(dest_path))
        print('[CACHE-OFFLINE] Reusing %s (%d rows)' % (dest_path.name, count_tsv_data_rows(dest_path)), flush=True)
        return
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


def load_ena_metadata(cache_dir, offline_cache_only=False):
    rr_path = cache_dir / 'ena_read_run_kp573.tsv'
    sm_path = cache_dir / 'ena_sample_kp573.tsv'
    download_ena_verified(
        'read_run',
        'study_accession,sample_accession,isolation_source,host,collection_date,country',
        rr_path,
        offline_cache_only=offline_cache_only,
    )
    download_ena_verified(
        'sample',
        'sample_accession,isolation_source,host,collection_date,country',
        sm_path,
        offline_cache_only=offline_cache_only,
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

    # Audit duplicate BioSample metadata discordances BEFORE deduplicating
    by_bs_raw = collections.defaultdict(list)
    non_bs_n = 0
    for row in raw_elig:
        nm = strval(row['name'])
        if BIOSAMPLE_RE.match(nm):
            by_bs_raw[nm].append((row['ST'], row['year'], row['country']))
        else:
            non_bs_n += 1

    discordant_bs = set()
    dup_st_disc = dup_yr_disc = dup_ct_disc = 0
    for nm, vals in by_bs_raw.items():
        if len(vals) <= 1:
            continue
        st_d = len({x[0] for x in vals}) > 1
        yr_d = len({x[1] for x in vals}) > 1
        ct_d = len({x[2] for x in vals}) > 1
        if st_d:
            dup_st_disc += 1
        if yr_d:
            dup_yr_disc += 1
        if ct_d:
            dup_ct_disc += 1
        if st_d or yr_d or ct_d:
            discordant_bs.add(nm)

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
        sb = standardize_source(src_raw, hst_raw)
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
            'has_anatomical_source': 1 if sb in ANATOMICAL_BUCKETS else 0,
            'has_host': 1 if hst_raw else 0,
            'source_bucket': sb,
            'dup_metadata_discordant': 1 if (is_bs and name in discordant_bs) else 0,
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
        'pipeline_version': 'c1_dualpath_v2_audited',
        'include_benchmarks': bool(include_benchmarks),
        'benchmark_9_list': sorted(BENCHMARK_9_FRAMES.keys()) if include_benchmarks else [],
        'pw_total_uuids': pw_total,
        'pw_metadata_eligible_uuids': pw_elig,
        'pw_duplicate_biosample_dropped': dup_dropped,
        'pw_non_biosample_records': non_bs_n,
        'dup_biosample_st_discordant': dup_st_disc,
        'dup_biosample_year_discordant': dup_yr_disc,
        'dup_biosample_country_discordant': dup_ct_disc,
        'dup_biosample_any_discordant': len(discordant_bs),
        'unique_biosamples_universe': len(universe),
        'unique_bioproject_mapped_universe': proj_counts_map['unique_bioproject'],
        'multi_bioproject_universe': proj_counts_map['multi_bioproject'],
        'unmapped_in_ena_universe': proj_counts_map['unmapped_in_ena'],
        'universe_ena_source_frac': sum(r['has_source'] for r in universe) / float(len(universe)),
        'universe_ena_anatomical_source_frac': sum(r['has_anatomical_source'] for r in universe) / float(len(universe)),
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
        'User-Agent': 'KlebIucOptionC1Audit/2.0',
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


def fetch_all_reports_sqlite(selected, db_path, rate=2.5, workers=4, offline_cache_only=False):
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
    print('[FETCH] Total records: %d | Cached: %d | Remaining: %d (rate=%.1f req/s, workers=%d)' % (
        len(selected), len(selected) - len(todo), len(todo), rate, workers
    ), flush=True)
    if offline_cache_only and todo:
        conn.close()
        raise RuntimeError('Offline cache-only mode requested but %d records are missing from %s' % (len(todo), db_path))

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


def run_details_concordance_audit(selected, db_path, n_audit=500, rate=2.0, seed='c1-details-audit-v1', offline_cache_only=False):
    """Deterministic platform-internal /api/genomes/details field concordance audit
    (verifies internal agreement on QC, species, ST, and studyAccession vs ENA BioProject;
    explicitly reports denominator and reasons for unchecked BioProject records).
    """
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
    if todo and not offline_cache_only:
        print('[AUDIT] Running platform-internal /details concordance check on %d remaining of %d records...' % (len(todo), len(sample)), flush=True)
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

    rows = []
    bp_unchecked_reasons = collections.Counter()
    for r in sample:
        row = cached.get(r['uuid'])
        if row is None:
            continue
        rows.append(row)
        if not row[5] and not row[3]:
            if r['proj_status'] != 'unique_bioproject':
                bp_unchecked_reasons['ena_' + r['proj_status']] += 1
            else:
                bp_unchecked_reasons['pw_details_missing_or_nonstandard_studyAccession'] += 1

    n_ok_req = sum(1 for x in rows if not x[5])
    n_bp_chk = sum(x[3] for x in rows)
    return {
        'audit_scope': 'platform_internal_field_concordance_not_external_biological_validation',
        'n_audited': len(rows),
        'n_fetched_ok': n_ok_req,
        'qc_agree_frac': sum(x[0] for x in rows) / float(max(1, n_ok_req)),
        'species_agree_frac': sum(x[1] for x in rows) / float(max(1, n_ok_req)),
        'st_agree_frac': sum(x[2] for x in rows) / float(max(1, n_ok_req)),
        'bioproject_checked_n': n_bp_chk,
        'bioproject_unchecked_n': max(0, n_ok_req - n_bp_chk),
        'bioproject_unchecked_reasons': dict(bp_unchecked_reasons),
        'bioproject_agree_frac': sum(x[4] for x in rows) / float(max(1, n_bp_chk)),
    }


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def _eval_stratified_model(recs, exp_fn, ref_fn, strata_fn=None, n_boot=1000, seed=20261210):
    """Evaluate unadjusted or stratified MH contrast with Sato (1989) RD CI,
    same-support crude baseline, fixed-N directly standardized RD, and BioProject-cluster bootstrap.
    """
    sub = [r for r in recs if r['status'] in ('detected_reported', 'not_detected_reported') and (exp_fn(r) or ref_fn(r))]
    if strata_fn is None:
        a = sum(1 for r in sub if exp_fn(r) and r['status'] == 'detected_reported')
        b = sum(1 for r in sub if exp_fn(r) and r['status'] == 'not_detected_reported')
        c = sum(1 for r in sub if ref_fn(r) and r['status'] == 'detected_reported')
        d = sum(1 for r in sub if ref_fn(r) and r['status'] == 'not_detected_reported')
        res = crude_2x2(a, b, c, d)
        bps = {r['bioproject'] for r in sub if r['proj_status'] == 'unique_bioproject'}
        return {
            'n_analyzed': a + b + c + d,
            'n_bioprojects': len(bps),
            'effective_n_bioprojects': '',
            'top_project_id': '',
            'top_project_weight_share': '',
            'both_arm_strata': '',
            'informative_strata': '',
            'same_support_crude_or': res['or'],
            'same_support_crude_ard': res['ard'],
            'or': res['or'], 'or_lo': res['or_lo'], 'or_hi': res['or_hi'], 'or_note': '',
            'ard': res['ard'], 'ard_lo': res['ard_lo'], 'ard_hi': res['ard_hi'],
            'std_n_ard': res['ard'],
            'p_cmh': res['p_value'],
            'p_rd_sato': res['p_value'],
            'boot_or_lo': '', 'boot_or_hi': '',
            'boot_ard_lo': '', 'boot_ard_hi': '',
            'cluster_boot_reliable': '',
        }

    groups = collections.defaultdict(lambda: [0, 0, 0, 0])
    group_bp = collections.defaultdict(set)
    for r in sub:
        k = strata_fn(r)
        if k is None:
            continue
        idx = (0 if r['status'] == 'detected_reported' else 1) if exp_fn(r) else (2 if r['status'] == 'detected_reported' else 3)
        groups[k][idx] += 1
        group_bp[k].add(r['bioproject'] if r['proj_status'] == 'unique_bioproject' else 'UNMAPPED_OR_MULTI')

    mh = mantel_haenszel(groups.values())

    # Group strata by BioProject for cluster-level diagnostics and bootstrap
    proj_strata = collections.defaultdict(list)
    supported = {k for k, t in groups.items() if t[0]+t[1] and t[2]+t[3]}
    cluster_valid = all(len(group_bp[k]) == 1 and 'UNMAPPED_OR_MULTI' not in group_bp[k] for k in supported)
    if cluster_valid:
        for k in supported:
            proj_strata[next(iter(group_bp[k]))].append(tuple(groups[k]))
        cb = cluster_bootstrap_mh(proj_strata, n_boot=n_boot, seed=seed)
    else:
        cb = {key: '' for key in ('effective_n_bioprojects', 'top_project_id', 'top_project_weight_share',
              'boot_or_lo', 'boot_or_hi', 'boot_ard_lo', 'boot_ard_hi', 'cluster_boot_reliable')}
        cb['n_bioprojects'] = len(set().union(*(group_bp[k] for k in supported)) - {'UNMAPPED_OR_MULTI'})

    return {
        'n_analyzed': mh['n_in_both_arm_strata'],
        'n_bioprojects': cb['n_bioprojects'],
        'effective_n_bioprojects': cb['effective_n_bioprojects'],
        'top_project_id': cb['top_project_id'],
        'top_project_weight_share': cb['top_project_weight_share'],
        'both_arm_strata': mh['both_arm_strata'],
        'informative_strata': mh['informative_strata'],
        'same_support_crude_or': mh['same_support_crude_or'],
        'same_support_crude_ard': mh['same_support_crude_ard'],
        'or': mh['mh_or'], 'or_lo': mh['mh_or_lo'], 'or_hi': mh['mh_or_hi'], 'or_note': mh['mh_or_note'],
        'ard': mh['mh_ard'], 'ard_lo': mh['mh_ard_lo'], 'ard_hi': mh['mh_ard_hi'],
        'std_n_ard': mh['std_n_ard'],
        'p_cmh': mh['cmh_p_value'],
        'p_rd_sato': mh['rd_p_value'],
        'boot_or_lo': cb['boot_or_lo'], 'boot_or_hi': cb['boot_or_hi'],
        'boot_ard_lo': cb['boot_ard_lo'], 'boot_ard_hi': cb['boot_ard_hi'],
        'cluster_boot_reliable': cb['cluster_boot_reliable'],
    }


def compute_aggregates_and_stats(records, out_dir, meta, audit_d, smoke_limit):
    """Compute strictly aggregated outputs & audited statistical models (ZERO strain-level tables)."""
    classifiable = [r for r in records if r['status'] in ('detected_reported', 'not_detected_reported')]
    st_counts = collections.Counter(r['status'] for r in records)
    indet_reasons = collections.Counter(r['call_reason'] for r in records if r['status'] == 'indeterminate')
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

    # 1. Annual summary (C1_all, LayerA_Tier1, LayerB_Top4, C1_excl_PRJNA288601)
    yr_rows = []
    for sub_name, sub_recs in [
        ('C2_expanded' if meta.get('include_benchmarks') else 'C1_all', records),
        ('LayerA_Tier1', [r for r in records if r['in_layer_A']]),
        ('LayerB_Top4', [r for r in records if r['in_layer_B']]),
        ('C2_expanded_excl_PRJNA288601' if meta.get('include_benchmarks') else 'C1_excl_PRJNA288601', [r for r in records if r['bioproject'] != 'PRJNA288601']),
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

    # 2. Sampling frame x period summary (Layer A Tier-1 projects with refined verified taxonomy)
    fp_rows = []
    by_fp = collections.defaultdict(list)
    for r in records:
        if r['in_layer_A'] or (meta.get('include_benchmarks') and r.get('in_benchmark_9')):
            frame = BENCHMARK_9_BROAD_CLASS.get(r['bioproject'], r['sampling_frame']) if r.get('in_benchmark_9') else r['sampling_frame']
            by_fp[(frame, r['period'])].append(r)
            by_fp[(frame, 'ALL')].append(r)
    for (fr, per) in sorted(by_fp):
        row = {'sampling_frame': fr, 'period': per}
        row.update(summarize_group(by_fp[(fr, per)]))
        fp_rows.append(row)
    write_tsv(out_dir / 'by_frame_period_summary.tsv', fp_rows,
              ['sampling_frame', 'period', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 3. Standardized ENA specimen source summary (fixed multi-category classifier)
    src_rows = []
    for sub_name, sub_recs in [
        ('C2_expanded' if meta.get('include_benchmarks') else 'C1_all', records),
        ('LayerA_Tier1', [r for r in records if r['in_layer_A']]),
        ('LayerB_Top4', [r for r in records if r['in_layer_B']]),
        ('C2_expanded_excl_PRJNA288601' if meta.get('include_benchmarks') else 'C1_excl_PRJNA288601', [r for r in records if r['bioproject'] != 'PRJNA288601']),
    ]:
        by_s = collections.defaultdict(list)
        for r in sub_recs:
            by_s[r['source_bucket']].append(r)
        for sb in sorted(by_s):
            row = {'subset': sub_name, 'source_bucket': sb}
            row.update(summarize_group(by_s[sb]))
            src_rows.append(row)
    write_tsv(out_dir / 'by_source_summary.tsv', src_rows,
              ['subset', 'source_bucket', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 4. Tier-1 BioProject aggregate summary + Period Matrix (for Table 1 and Fig 4d)
    t1_rows = []
    t1_pm_rows = []
    by_t1 = collections.defaultdict(list)
    for r in records:
        if r['in_layer_A']:
            by_t1[r['bioproject']].append(r)
    for bp in sorted(by_t1):
        recs = by_t1[bp]
        pc = collections.Counter(r['period'] for r in recs)
        row = {
            'BioProject': bp,
            'sampling_frame': CURATED_TIER1_FRAMES.get(bp, 'Other'),
            'n_distinct_STs': len({r['st'] for r in recs}),
            'n_countries': len({r['country'] for r in recs}),
            'min_year': min(r['year'] for r in recs),
            'max_year': max(r['year'] for r in recs),
            'early_n': pc['early_le2018'],
            'mid_n': pc['mid_2019_2021'],
            'late_n': pc['late_ge2022'],
            'has_both_early_and_late': 1 if (pc['early_le2018'] > 0 and pc['late_ge2022'] > 0) else 0,
            'ena_source_valid_pct': round(100.0 * sum(r['has_source'] for r in recs) / float(len(recs)), 1),
            'ena_anatomical_source_pct': round(100.0 * sum(r['has_anatomical_source'] for r in recs) / float(len(recs)), 1),
        }
        row.update(summarize_group(recs))
        t1_rows.append(row)
        for per in ('early_le2018', 'mid_2019_2021', 'late_ge2022'):
            precs = [r for r in recs if r['period'] == per]
            pm = {'BioProject': bp, 'sampling_frame': row['sampling_frame'], 'period': per}
            pm.update(summarize_group(precs))
            t1_pm_rows.append(pm)
    t1_rows.sort(key=lambda x: -x['total'])
    write_tsv(out_dir / 'tier1_bioproject_summary.tsv', t1_rows,
              ['BioProject', 'sampling_frame', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct',
               'prop', 'ci_lo', 'ci_hi', 'n_distinct_STs', 'n_countries', 'min_year', 'max_year', 'early_n', 'mid_n', 'late_n',
               'has_both_early_and_late', 'ena_source_valid_pct', 'ena_anatomical_source_pct'])
    write_tsv(out_dir / 'tier1_bioproject_period_matrix.tsv', t1_pm_rows,
              ['BioProject', 'sampling_frame', 'period', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable', 'determinable_pct', 'prop', 'ci_lo', 'ci_hi'])

    # 4b. Landmark 9 Benchmark Cohorts (single-period external reference table ONLY when --include-benchmarks)
    bm_rows = []
    by_bm = collections.defaultdict(list)
    for r in records:
        if r.get('in_benchmark_9'):
            by_bm[r['bioproject']].append(r)
    for bp in sorted(by_bm):
        recs = by_bm[bp]
        pc = collections.Counter(r['period'] for r in recs)
        ov_n = sum(1 for r in recs if r['in_layer_A'] or r['in_layer_B'])
        row = {
            'BioProject': bp,
            'benchmark_label': BENCHMARK_9_FRAMES.get(bp, bp),
            'broad_frame': BENCHMARK_9_BROAD_CLASS.get(bp, 'Other'),
            'n_distinct_STs': len({r['st'] for r in recs}),
            'n_countries': len({r['country'] for r in recs}),
            'min_year': min(r['year'] for r in recs),
            'max_year': max(r['year'] for r in recs),
            'early_n': pc['early_le2018'],
            'mid_n': pc['mid_2019_2021'],
            'late_n': pc['late_ge2022'],
            'overlap_with_C1_n': ov_n,
            'net_new_C2_n': len(recs) - ov_n,
            'ena_source_valid_pct': round(100.0 * sum(r['has_source'] for r in recs) / float(len(recs)), 1),
        }
        row.update(summarize_group(recs))
        bm_rows.append(row)
    bm_rows.sort(key=lambda x: -x['total'])
    if bm_rows:
        write_tsv(out_dir / 'benchmark_9cohorts_summary.tsv', bm_rows,
                  ['BioProject', 'benchmark_label', 'broad_frame', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'classifiable',
                   'determinable_pct', 'prop', 'ci_lo', 'ci_hi', 'n_distinct_STs', 'n_countries', 'min_year', 'max_year',
                   'early_n', 'mid_n', 'late_n', 'overlap_with_C1_n', 'net_new_C2_n', 'ena_source_valid_pct'])

    # C2 is descriptive only: do not compute expanded-set temporal inference.
    temporal_support = {}
    support_rows = []
    mixed_n = mixed_yc = mixed_pc = mixed_pcs = 0
    if not meta.get('include_benchmarks'):
        # 5. Separate Temporal Exposure Common-Support vs Outcome-Coexistence Diagnostics (Codex M4!)
        by_bs_st = collections.defaultdict(list)
        for r in records:
            if r['proj_status'] == 'unique_bioproject':
                by_bs_st[(r['bioproject'], r['st'])].append(r)

        support_rows = []
        mixed_n = mixed_yc = mixed_pc = mixed_pcs = 0
        temporal_support = {}
        for c_name, p_exp, p_ref in [
            ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
            ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
        ]:
            both_all = both_no288 = both_shared_ct = both_shared_ct_src = 0
            inf_all = inf_no288 = 0
            n_both_all = n_both_no288 = 0
            bps_all = set()
            bps_no288 = set()
            for (bp, st), recs in by_bs_st.items():
                re_exp = [r for r in recs if r['period'] == p_exp and r['status'] != 'indeterminate']
                re_ref = [r for r in recs if r['period'] == p_ref and r['status'] != 'indeterminate']
                if not (re_exp and re_ref):
                    continue
                both_all += 1
                n_pair = len(re_exp) + len(re_ref)
                n_both_all += n_pair
                bps_all.add(bp)
                pos_pair = sum(1 for r in (re_exp + re_ref) if r['status'] == 'detected_reported')
                is_inf = (0 < pos_pair < n_pair)
                if is_inf:
                    inf_all += 1
                if bp != 'PRJNA288601':
                    both_no288 += 1
                    n_both_no288 += n_pair
                    bps_no288.add(bp)
                    if is_inf:
                        inf_no288 += 1
                if {r['country'] for r in re_exp} & {r['country'] for r in re_ref}:
                    both_shared_ct += 1
                if {(r['country'], r['source_bucket']) for r in re_exp if r['has_anatomical_source']} & {(r['country'], r['source_bucket']) for r in re_ref if r['has_anatomical_source']}:
                    both_shared_ct_src += 1
            temporal_support[c_name] = {
                'total_bioproject_st_strata': len(by_bs_st),
                'both_period_strata_all': both_all,
                'both_period_n_all': n_both_all,
                'both_period_bioprojects_all': len(bps_all),
                'both_period_shared_country_strata': both_shared_ct,
                'both_period_shared_country_anatomical_source_strata': both_shared_ct_src,
                'informative_discordant_strata_all': inf_all,
                'both_period_strata_excl_PRJNA288601': both_no288,
                'both_period_n_excl_PRJNA288601': n_both_no288,
                'both_period_bioprojects_excl_PRJNA288601': len(bps_no288),
                'informative_discordant_strata_excl_PRJNA288601': inf_no288,
            }

        for (bp, st), recs in sorted(by_bs_st.items()):
            sg = summarize_group(recs)
            pos = [r for r in recs if r['status'] == 'detected_reported']
            neg = [r for r in recs if r['status'] == 'not_detected_reported']
            yc_shared = len({(r['year'], r['country']) for r in pos} & {(r['year'], r['country']) for r in neg})
            pc_shared = len({(r['period'], r['country']) for r in pos} & {(r['period'], r['country']) for r in neg})
            pcs_shared = len(
                {(r['period'], r['country'], r['source_bucket']) for r in pos if r['has_anatomical_source']}
                & {(r['period'], r['country'], r['source_bucket']) for r in neg if r['has_anatomical_source']}
            )
            p_counts = collections.Counter(r['period'] for r in recs if r['status'] != 'indeterminate')
            both_el = 1 if (p_counts['early_le2018'] > 0 and p_counts['late_ge2022'] > 0) else 0
            both_em = 1 if (p_counts['early_le2018'] > 0 and p_counts['mid_2019_2021'] > 0) else 0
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
                'early_classifiable': p_counts['early_le2018'],
                'mid_classifiable': p_counts['mid_2019_2021'],
                'late_classifiable': p_counts['late_ge2022'],
                'has_both_early_and_late': both_el,
                'has_both_early_and_mid': both_em,
                'outcome_coexist_year_country_cells': yc_shared,
                'outcome_coexist_period_country_cells': pc_shared,
                'outcome_coexist_period_country_source_cells': pcs_shared,
                'anatomical_source_missing_n': sum(1 - r['has_anatomical_source'] for r in recs),
            })
        write_tsv(out_dir / 'BioProject_ST_aggregate_support.tsv', support_rows,
                  ['BioProject', 'ST', 'total', 'detected_reported', 'not_detected_reported', 'indeterminate', 'determinable_pct',
                   'early_classifiable', 'mid_classifiable', 'late_classifiable', 'has_both_early_and_late', 'has_both_early_and_mid',
                   'outcome_coexist_year_country_cells', 'outcome_coexist_period_country_cells', 'outcome_coexist_period_country_source_cells',
                   'anatomical_source_missing_n'])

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

        # 7. Core Statistical Models (with same-support crude, Sato 1989 RD CI, G_eff, cluster bootstrap)
        MODEL_FIELDS = [
            'model', 'contrast', 'estimand_scope', 'n_analyzed', 'n_bioprojects', 'effective_n_bioprojects',
            'top_project_id', 'top_project_weight_share', 'both_arm_strata', 'informative_strata',
            'same_support_crude_or', 'same_support_crude_ard',
            'or', 'or_lo', 'or_hi', 'or_note',
            'ard', 'ard_lo', 'ard_hi', 'std_n_ard',
            'p_cmh', 'p_rd_sato',
            'boot_or_lo', 'boot_or_hi', 'boot_ard_lo', 'boot_ard_hi', 'cluster_boot_reliable',
        ]
        model_rows = []
        boot_reps = 200 if smoke_limit else 1000

        for contrast_name, exp_p, ref_p in [
            ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
            ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
        ]:
            exp_fn = lambda r, ep=exp_p: r['period'] == ep
            ref_fn = lambda r, rp=ref_p: r['period'] == rp
            specs = [
                ('Crude_Pooled_C1', 'exploratory_unadjusted', records, None),
                ('Crude_LayerA_Tier1', 'exploratory_unadjusted', [r for r in records if r['in_layer_A']], None),
                ('Crude_LayerB_Top4', 'exploratory_unadjusted', [r for r in records if r['in_layer_B']], None),
                ('Crude_C1_LeaveOut_PRJNA288601', 'sensitivity', [r for r in records if r['bioproject'] != 'PRJNA288601'], None),
                ('MH_Stratified_ST', 'primary_stratified', records, lambda r: r['st']),
                ('MH_Stratified_BioProject', 'primary_stratified', records, lambda r: r['bioproject'] if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_Stratified_BioProject_x_ST', 'primary_within_project', records, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_Stratified_BioProject_x_ST_x_AnatomicalSource', 'sensitivity_complete_source', [r for r in records if r['has_anatomical_source']], lambda r: (r['bioproject'], r['st'], r['source_bucket']) if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_BioProject_x_ST_LeaveOut_PRJNA288601', 'primary_sensitivity_leaveout', [r for r in records if r['bioproject'] != 'PRJNA288601'], lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_BioProject_x_ST_LeaveOut_PRJNA288601_and_PRJNA1438095', 'sensitivity_leaveout', [r for r in records if r['bioproject'] not in ('PRJNA288601', 'PRJNA1438095')], lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
                ('MH_LayerA_Tier1_BP_x_ST', 'sensitivity_layer', [r for r in records if r['in_layer_A']], lambda r: (r['bioproject'], r['st'])),
                ('MH_LayerB_Top4_BP_x_ST', 'sensitivity_layer', [r for r in records if r['in_layer_B']], lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
                ('Crude_AMR_CRE_Tier1', 'exploratory_frame', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'AMR_CRE_Surveillance'], None),
                ('MH_AMR_CRE_Tier1_BP_x_ST', 'exploratory_frame', [r for r in records if r['in_layer_A'] and r['sampling_frame'] == 'AMR_CRE_Surveillance'], lambda r: (r['bioproject'], r['st'])),
                ('MH_Hospital_EDSHAT_BP_x_ST', 'exploratory_frame', [r for r in records if r['bioproject'] == 'PRJNA475751'], lambda r: (r['bioproject'], r['st'])),
                ('MH_Carriage_ARCH_BP_x_ST', 'exploratory_frame', [r for r in records if r['bioproject'] == 'PRJNA962904'], lambda r: (r['bioproject'], r['st'])),
                ('MH_Unverified_BSI_PRJNA1438095_BP_x_ST', 'exploratory_frame', [r for r in records if r['bioproject'] == 'PRJNA1438095'], lambda r: (r['bioproject'], r['st'])),
            ]
            for m_name, scope, m_recs, s_fn in specs:
                rdict = _eval_stratified_model(m_recs, exp_fn, ref_fn, s_fn, n_boot=boot_reps)
                row = {'model': m_name, 'contrast': contrast_name, 'estimand_scope': scope}
                row.update(rdict)
                model_rows.append(row)

        # Marginal IRLS logistic regression with BioProject-cluster sandwich SEs (explicitly NOT within-BioProject FE)
        def run_marginal_logit(subset_recs, model_label, scope_label):
            cl_recs = [r for r in subset_recs if r['status'] in ('detected_reported', 'not_detected_reported') and r['proj_status'] == 'unique_bioproject']
            if len(cl_recs) < 30:
                return
            top_sts = [k for k, _ in collections.Counter(r['st'] for r in cl_recs).most_common(12)]
            frames = [
                'AMR_CRE_Surveillance', 'Umbrella_HAI_PRJNA288601', 'Carriage_Surveillance_ARCH',
                'Hospital_HAI_Surveillance_EDSHAT', 'Unverified_BSI_PRJNA1438095',
            ]
            frames = [fr for fr in frames if any(r['sampling_frame'] == fr for r in cl_recs)]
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
                    'model': model_label,
                    'contrast': cname,
                    'estimand_scope': scope_label,
                    'n_analyzed': fit.get('n', 0),
                    'n_bioprojects': fit.get('n_clusters', 0),
                    'effective_n_bioprojects': fit.get('effective_n_clusters', ''),
                    'top_project_id': fit.get('top_cluster_id', ''),
                    'top_project_weight_share': fit.get('top_cluster_share', ''),
                    'both_arm_strata': '',
                    'informative_strata': '',
                    'same_support_crude_or': '',
                    'same_support_crude_ard': '',
                    'or': pr.get('or'), 'or_lo': pr.get('or_lo'), 'or_hi': pr.get('or_hi'),
                    'or_note': 'marginal_not_within_project_FE',
                    'ard': '', 'ard_lo': '', 'ard_hi': '', 'std_n_ard': '',
                    'p_cmh': '', 'p_rd_sato': pr.get('p_cluster'),
                    'boot_or_lo': '', 'boot_or_hi': '', 'boot_ard_lo': '', 'boot_ard_hi': '',
                    'cluster_boot_reliable': (fit.get('effective_n_clusters', 0) >= 5.0),
                })

        run_marginal_logit(records, 'Marginal_Logit_Top12ST_Frame_ClusterSE', 'exploratory_marginal')
        run_marginal_logit([r for r in records if r['bioproject'] != 'PRJNA288601'], 'Marginal_Logit_Top12ST_Frame_LeaveOut_PRJNA288601', 'sensitivity_marginal')

        write_tsv(out_dir / 'temporal_model_comparison.tsv', model_rows, MODEL_FIELDS)

        # 7b. Leave-One-BioProject-Out (LOPO) influence audit for primary MH BP x ST
        lopo_rows = []
        for contrast_name, exp_p, ref_p in [
            ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
            ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
        ]:
            exp_fn = lambda r, ep=exp_p: r['period'] == ep
            ref_fn = lambda r, rp=ref_p: r['period'] == rp
            # Identify contributing BioProjects with >= 20 both-arm samples in BP x ST
            bp_contrib = collections.Counter()
            by_bpst = collections.defaultdict(lambda: [0, 0])
            for r in classifiable:
                if r['proj_status'] == 'unique_bioproject' and (exp_fn(r) or ref_fn(r)):
                    by_bpst[(r['bioproject'], r['st'])][0 if exp_fn(r) else 1] += 1
            for (bp, st), (n1, n0) in by_bpst.items():
                if n1 > 0 and n0 > 0:
                    bp_contrib[bp] += (n1 + n0)
            for bp, bp_n in bp_contrib.most_common(12):
                if bp_n < 20:
                    continue
                rdict = _eval_stratified_model(
                    [r for r in records if r['bioproject'] != bp],
                    exp_fn, ref_fn,
                    lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None,
                    n_boot=200,
                )
                row = {'excluded_BioProject': bp, 'excluded_both_arm_n': bp_n, 'contrast': contrast_name}
                row.update(rdict)
                lopo_rows.append(row)
        write_tsv(out_dir / 'leave_one_project_out.tsv', lopo_rows,
                  ['excluded_BioProject', 'excluded_both_arm_n', 'contrast', 'n_analyzed', 'n_bioprojects',
                   'effective_n_bioprojects', 'top_project_id', 'top_project_weight_share',
                   'both_arm_strata', 'informative_strata', 'same_support_crude_ard',
                   'or', 'or_lo', 'or_hi', 'ard', 'ard_lo', 'ard_hi', 'std_n_ard', 'p_cmh', 'p_rd_sato'])

        # 7c. Alternative Window (2012-2024), Alternative Cutoff (>=2020 vs <=2019), & Duplicate-Discordance Sensitivity
        sens_rows = []
        w_recs = [r for r in records if 2012 <= r['year'] <= 2024]
        clean_dup_recs = [r for r in records if not r['dup_metadata_discordant']]
        sens_specs = [
            ('Window_2012_2024_Crude', 'late_2022_2024_vs_early_2012_2018', w_recs, lambda r: r['year'] >= 2022, lambda r: r['year'] <= 2018, None),
            ('Window_2012_2024_MH_BP_x_ST', 'late_2022_2024_vs_early_2012_2018', w_recs, lambda r: r['year'] >= 2022, lambda r: r['year'] <= 2018, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Window_2012_2024_MH_BP_x_ST_LeaveOut_PRJNA288601', 'late_2022_2024_vs_early_2012_2018', [r for r in w_recs if r['bioproject'] != 'PRJNA288601'], lambda r: r['year'] >= 2022, lambda r: r['year'] <= 2018, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Cutoff_ge2020_vs_pre2020_Crude', 'ge2020_vs_le2019', records, lambda r: r['year'] >= 2020, lambda r: r['year'] <= 2019, None),
            ('Cutoff_ge2020_vs_pre2020_MH_BP_x_ST', 'ge2020_vs_le2019', records, lambda r: r['year'] >= 2020, lambda r: r['year'] <= 2019, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Cutoff_ge2020_vs_pre2020_MH_BP_x_ST_LeaveOut_PRJNA288601', 'ge2020_vs_le2019', [r for r in records if r['bioproject'] != 'PRJNA288601'], lambda r: r['year'] >= 2020, lambda r: r['year'] <= 2019, lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Excl_DupDiscordant_MH_BP_x_ST', 'late_ge2022_vs_early_le2018', clean_dup_recs, lambda r: r['period'] == 'late_ge2022', lambda r: r['period'] == 'early_le2018', lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
            ('Excl_DupDiscordant_LeaveOut_PRJNA288601', 'late_ge2022_vs_early_le2018', [r for r in clean_dup_recs if r['bioproject'] != 'PRJNA288601'], lambda r: r['period'] == 'late_ge2022', lambda r: r['period'] == 'early_le2018', lambda r: (r['bioproject'], r['st']) if r['proj_status'] == 'unique_bioproject' else None),
        ]
        for s_name, c_name, s_recs, e_fn, r_fn, st_fn in sens_specs:
            rdict = _eval_stratified_model(s_recs, e_fn, r_fn, st_fn, n_boot=boot_reps)
            row = {'model': s_name, 'contrast': c_name, 'estimand_scope': 'sensitivity'}
            row.update(rdict)
            sens_rows.append(row)
        write_tsv(out_dir / 'sensitivity_windows_and_cutoffs.tsv', sens_rows, MODEL_FIELDS)

        # 8. Within-Clone Temporal Models for ST258, ST11, ST147, ST307 (WITH Leave-PRJNA288601-Out!)
        clone_model_rows = []
        for st in TOP4_CLONES:
            srecs = [r for r in records if r['st'] == st]
            srecs_no288 = [r for r in srecs if r['bioproject'] != 'PRJNA288601']
            for contrast_name, exp_p, ref_p in [
                ('late_ge2022_vs_early_le2018', 'late_ge2022', 'early_le2018'),
                ('mid_2019_2021_vs_early_le2018', 'mid_2019_2021', 'early_le2018'),
            ]:
                e_fn = lambda r, ep=exp_p: r['period'] == ep
                r_fn = lambda r, rp=ref_p: r['period'] == rp
                for est_name, sub_r, s_fn in [
                    ('Crude', srecs, None),
                    ('MH_by_BioProject', srecs, lambda r: r['bioproject'] if r['proj_status'] == 'unique_bioproject' else None),
                    ('MH_by_BioProject_LeaveOut_PRJNA288601', srecs_no288, lambda r: r['bioproject'] if r['proj_status'] == 'unique_bioproject' else None),
                    ('MH_by_BioProject_x_AnatomicalSource', [r for r in srecs if r['has_anatomical_source']], lambda r: (r['bioproject'], r['source_bucket']) if r['proj_status'] == 'unique_bioproject' else None),
                ]:
                    rd = _eval_stratified_model(sub_r, e_fn, r_fn, s_fn, n_boot=boot_reps)
                    row = {'ST': 'ST' + st, 'contrast': contrast_name, 'estimator': est_name}
                    row.update(rd)
                    clone_model_rows.append(row)
        write_tsv(out_dir / 'top4_clones_temporal_models.tsv', clone_model_rows,
                  ['ST', 'contrast', 'estimator', 'n_analyzed', 'n_bioprojects', 'effective_n_bioprojects',
                   'top_project_id', 'top_project_weight_share', 'both_arm_strata', 'informative_strata',
                   'same_support_crude_or', 'same_support_crude_ard',
                   'or', 'or_lo', 'or_hi', 'or_note',
                   'ard', 'ard_lo', 'ard_hi', 'std_n_ard',
                   'p_cmh', 'p_rd_sato', 'boot_ard_lo', 'boot_ard_hi', 'cluster_boot_reliable'])

    # Save JSON summaries
    stats_summary = {
        'temporal_exposure_support': temporal_support,
        'outcome_coexistence_diagnostics': {
            'note': 'Measures coexistence of detected_reported and not_detected_reported records within BioProject x ST strata (NOT temporal comparability and NOT strictly nested).',
            'total_bioproject_st_strata': len(support_rows),
            'mixed_status_strata': mixed_n,
            'mixed_with_shared_year_country': mixed_yc,
            'mixed_with_shared_period_country': mixed_pc,
            'mixed_with_shared_period_country_anatomical_source': mixed_pcs,
        },
        'indeterminate_bounds': {
            'primary_prop': n_det / float(n_cls) if n_cls else 0.0,
            'lower_bound_prop': n_det / float(n_tot) if n_tot else 0.0,
            'upper_bound_prop': (n_det + n_ind) / float(n_tot) if n_tot else 0.0,
            'indeterminate_n': n_ind,
            'indeterminate_pct': round(100.0 * n_ind / float(max(1, n_tot)), 3),
            'indeterminate_reasons': dict(indet_reasons),
        },
    }
    (out_dir / 'statistical_summary.json').write_text(json.dumps(stats_summary, indent=2), encoding='utf-8')

    manifest = dict(meta)
    manifest['selected_total'] = n_tot
    manifest['selected_classifiable_total'] = n_cls
    manifest['selected_status_counts'] = dict(st_counts)
    manifest['analysis_scope'] = 'descriptive_external_reference' if meta.get('include_benchmarks') else 'C1_primary'
    manifest['c1_union_total'] = sum(1 for r in records if r['in_layer_A'] or r['in_layer_B'])
    manifest['cohort_field_scope'] = 'selected_* denotes current selection; c1_* denotes original two-layer union'

    manifest.update({
        'completed_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
        'smoke_test_limit': smoke_limit,
        'c1_selected_total': n_tot,
        'c1_classifiable_total': n_cls,
        'c1_status_counts': dict(st_counts),
        'c1_indeterminate_reasons': dict(indet_reasons),
        'c1_layer_A_total': sum(r['in_layer_A'] for r in records),
        'c1_layer_B_total': sum(r['in_layer_B'] for r in records),
        'c1_both_layers_total': sum(1 for r in records if r['in_layer_A'] and r['in_layer_B']),
        'c2_benchmark_9_total': sum(r.get('in_benchmark_9', 0) for r in records),
        'c1_ena_source_frac': sum(r['has_source'] for r in records) / float(max(1, n_tot)),
        'c1_ena_anatomical_source_frac': sum(r['has_anatomical_source'] for r in records) / float(max(1, n_tot)),
        'c1_ena_host_frac': sum(r['has_host'] for r in records) / float(max(1, n_tot)),
        'c1_dup_discordant_n': sum(r['dup_metadata_discordant'] for r in records),
        'details_concordance_audit': audit_d,
        'privacy_and_scope_guard': 'Aggregate-only public outputs; no accession-level iuc tables, no iuc subtypes, no virulence combinations, no functional predictions.',
    })
    if meta.get('include_benchmarks'):
        primary_records = [r for r in records if r['in_layer_A'] or r['in_layer_B']]
        primary_status = collections.Counter(r['status'] for r in primary_records)
        primary_total = len(primary_records)
        manifest.update({
            'c1_selected_total': primary_total,
            'c1_classifiable_total': primary_status['detected_reported'] + primary_status['not_detected_reported'],
            'c1_status_counts': dict(primary_status),
            'c1_indeterminate_reasons': dict(collections.Counter(r['call_reason'] for r in primary_records if r['status']=='indeterminate')),
            'c1_ena_source_frac': sum(r['has_source'] for r in primary_records)/float(max(1,primary_total)),
            'c1_ena_anatomical_source_frac': sum(r['has_anatomical_source'] for r in primary_records)/float(max(1,primary_total)),
            'c1_ena_host_frac': sum(r['has_host'] for r in primary_records)/float(max(1,primary_total)),
            'c1_dup_discordant_n': sum(r['dup_metadata_discordant'] for r in primary_records),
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
    for p in staged:
        if 'cache' in p or 'sqlite' in p or 'records.tsv' in p:
            raise RuntimeError('Safety guard blocked staging of cache/strain-level file: ' + p)
    if staged:
        subprocess.run(['git', 'commit', '-m', 'Add audited Option C1 dual-path iuc results ' + run_id, '--', rel], cwd=str(repo), check=True)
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

    # Audited specimen source standardization unit tests (post-review edge cases)
    assert standardize_source('missing') == 'Missing'
    assert standardize_source('missing: third party data') == 'Missing'
    assert standardize_source('Blood culture') == 'Bloodstream_Sterile'
    assert standardize_source('pleural fluid') == 'Bloodstream_Sterile'
    assert standardize_source('non-sterile swab') == 'Unspecified_Clinical_Or_Other'
    assert standardize_source('bloody stool') == 'Rectal_Fecal_Carriage'
    assert standardize_source('faeces') == 'Rectal_Fecal_Carriage'
    assert standardize_source('faecal') == 'Rectal_Fecal_Carriage'
    assert standardize_source('rectum swab') == 'Rectal_Fecal_Carriage'
    assert standardize_source('perianal colonisation') == 'Rectal_Fecal_Carriage'
    assert standardize_source('balf') == 'Respiratory'
    assert standardize_source('tracheal aspirate') == 'Respiratory'
    assert standardize_source('urine') == 'Urinary'
    assert standardize_source('dog urine') == 'Animal_Environment_Food'
    assert standardize_source('urine', raw_host='Canis lupus familiaris') == 'Animal_Environment_Food'
    assert standardize_source('patient or hospital wastewater site') == 'Ambiguous_Or_MultiSite'
    assert standardize_source('urine/rectal swab') == 'Ambiguous_Or_MultiSite'
    assert standardize_source('human') == 'Unspecified_Host_Or_Setting'
    assert standardize_source('Homo sapiens') == 'Unspecified_Host_Or_Setting'
    assert standardize_source('clinical sample') == 'Unspecified_Clinical_Or_Other'

    msg = stats_self_tests()
    print('PASS: Option C1 v2 parser, audited source standardization, and statistical engine verified.')
    print('  ' + msg)


def main():
    ap = argparse.ArgumentParser(description='Audited Option C1 Dual-Path K. pneumoniae iuc pipeline (v2).')
    ap.add_argument('--run-id', default='c1_dualpath_v2')
    ap.add_argument('--cache-id', default='', help='Existing cache folder name to reuse ENA/SQLite cache (defaults to --run-id)')
    ap.add_argument('--include-benchmarks', action='store_true', help='Add 9 external single-period reference benchmark cohorts')
    ap.add_argument('--offline-cache-only', action='store_true', help='Fail if any API call would be needed; recompute purely from local ENA+SQLite cache')
    ap.add_argument('--rate', type=float, default=3.0, help='Pathogenwatch API requests/sec (default 3.0)')
    ap.add_argument('--workers', type=int, default=16, help='Concurrent Keep-Alive worker threads (default 16)')
    ap.add_argument('--details-audit-n', type=int, default=500, help='Deterministic /details concordance audit size')
    ap.add_argument('--smoke-test', type=int, default=0, help='Optional limit for fast end-to-end test (0 = full)')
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
    if (out_dir / 'run_manifest.json').exists():
        raise FileExistsError('Completed results are frozen. Use a new --run-id; report-only rebuilds belong in a separate revision directory.')
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    print('=== AUDITED OPTION %s DUAL-PATH STUDY PIPELINE: %s (cache=%s, offline=%s) ===' % (
        'C2 (+9 EXTERNAL BENCHMARKS)' if args.include_benchmarks else 'C1', args.run_id, cache_name, args.offline_cache_only
    ), flush=True)
    bs_to_proj, bs_source, bs_host = load_ena_metadata(cache_dir, offline_cache_only=args.offline_cache_only)
    selected, meta = build_c1_cohort(pw_screen, bs_to_proj, bs_source, bs_host, include_benchmarks=args.include_benchmarks)
    print('[COHORT] Universe=%d unique BioSamples | Tier1=%d projects | Selected=%d | DupDiscordant=%d' % (
        meta['unique_biosamples_universe'], meta['tier1_projects_count'], len(selected), meta['dup_biosample_any_discordant']
    ), flush=True)
    if meta['tier1_projects_count'] < 15:
        raise RuntimeError(
            'Refusing to run on incomplete ENA BioProject map: found only %d Tier-1 projects (expected >=15, full=18).' % meta['tier1_projects_count']
        )

    if args.smoke_test > 0:
        selected = sorted(
            selected,
            key=lambda r: hashlib.sha256(('smoke:' + r['uuid']).encode('utf-8')).hexdigest(),
        )[:args.smoke_test]
        print('[SMOKE] Subsampled to %d deterministic records.' % len(selected), flush=True)

    db_path = cache_dir / 'report_cache.sqlite'
    rep_map = fetch_all_reports_sqlite(selected, db_path, rate=args.rate, workers=args.workers, offline_cache_only=args.offline_cache_only)

    audit_n = min(args.details_audit_n, 10 if args.smoke_test > 0 else args.details_audit_n)
    audit_d = run_details_concordance_audit(selected, db_path, n_audit=audit_n, rate=min(args.rate, 2.0), offline_cache_only=args.offline_cache_only)

    enriched = []
    for r in selected:
        rep = rep_map.get(r['uuid'], {'status': 'indeterminate', 'call_reason': 'missing_from_cache'})
        rec = dict(r)
        rec['status'] = rep['status']
        rec['call_reason'] = rep['call_reason']
        enriched.append(rec)

    print('[STATS] Computing audited aggregates, Sato-1989 MH, same-support baselines, LOPO & window sensitivities...', flush=True)
    from revision_reporting import production_provenance
    # Snapshot actual source/cache bytes for future runs only. No private paths exported.
    meta['production_provenance'] = production_provenance(
        HERE, {'metadata_screen': pw_screen,
               'ena_read_run': cache_dir / 'ena_read_run_kp573.tsv',
               'ena_sample': cache_dir / 'ena_sample_kp573.tsv'},
        cache_name, {'reports_sqlite': db_path})
    manifest, stats_summary = compute_aggregates_and_stats(enriched, out_dir, meta, audit_d, args.smoke_test)

    print('[DELIVERABLES] Building upgraded figures, English draft, Chinese summary & HTML report...', flush=True)
    deliv = create_deliverables(out_dir)
    print('[DONE] Deliverables:', json.dumps(deliv), flush=True)

    if args.git_publish:
        git_publish_results(out_dir, args.run_id)


if __name__ == '__main__':
    main()
