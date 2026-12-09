#!/usr/bin/env python3
"""Independent offline denominator/selection/stratum audit of an archived run."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path


def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def verify(root):
    m=json.loads((root/'run_manifest.json').read_text(encoding='utf8'))
    selection=json.loads((root/'selection_manifest.json').read_text(encoding='utf8'))
    metadata=rows(root/'metadata_screen.tsv')
    pilot=rows(root/'pilot_records.tsv')
    summary=rows(root/'descriptive_comparison.tsv')
    support=rows(root/'BioProject_ST_support.tsv')
    states=('detected_reported','not_detected_reported','indeterminate')
    assert len(metadata)==m['unique_UUIDs']==len({r['uuid'] for r in metadata})
    eligible=[r for r in metadata if not r['exclusion_reason']]
    assert len(eligible)==m['metadata_eligible_UUIDs']==selection['eligible_UUIDs']
    ranked=sorted(eligible,key=lambda r:hashlib.sha256((selection['seed']+':'+r['uuid']).encode()).hexdigest())
    assert [r['uuid'] for r in ranked[:m['pilot_requested']]]==selection['selected_UUIDs']==[r['uuid'] for r in pilot]
    analytic=[r for r in pilot if r['included']=='1']
    assert len(analytic)==m['pilot_analyzed']
    calls=collections.Counter(r['status'] for r in analytic)
    assert set(calls).issubset(states)
    assert all(calls[s]==m['pilot_status_counts'].get(s,0) for s in states)
    bs=[r['BioSample'] for r in analytic if r['BioSample']]
    assert len(bs)==len(set(bs))
    eligible_index={r['uuid']:r for r in eligible}
    for r in analytic:
        assert r['QC_verified']=='True'
        assert all(r[k]==eligible_index[r['uuid']][k] for k in ['ST','year','country'])
    for r in summary:
        selected=[p for p in analytic if (p[r['dimension']] or 'UNRESOLVED')==r['value']]
        c=collections.Counter(p['status'] for p in selected)
        assert all(int(r[s])==c[s] for s in states)
    for r in support:
        group=[p for p in analytic if p['BioProject']==r['BioProject'] and p['ST']==r['ST']]
        c=collections.Counter(p['status'] for p in group)
        assert all(int(r[s])==c[s] for s in states)
        pos=[p for p in group if p['status']==states[0]]
        neg=[p for p in group if p['status']==states[1]]
        for keys,column in [(('year','country'),'shared_year_country_cells'),(('year','country','source'),'shared_year_country_source_cells')]:
            cells=lambda rr:{tuple(p[k] for k in keys) for p in rr if all(p[k] for k in keys)}
            assert len(cells(pos)&cells(neg))==int(r[column])
    from PIL import Image
    exports=[]
    for p in sorted((root/'deliverables').glob('Figure*.png')):
        with Image.open(p) as im:
            im.verify()
        with Image.open(p) as im:
            exports.append(dict(file=p.name,pixels=im.size,dpi=im.info.get('dpi'),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        pdf=p.with_suffix('.pdf').read_bytes()
        assert pdf.startswith(b'%PDF') and b'/FontFile2' in pdf
    assert len(exports)==3
    result=dict(status='PASS',metadata_rows=len(metadata),eligible_rows=len(eligible),pilot_rows=len(pilot),
                analyzed_rows=len(analytic),status_counts=dict(calls),selection_recomputed=True,
                all_category_counts_recomputed=True,all_project_ST_counts_and_overlap_recomputed=True,
                no_duplicate_nonmissing_BioSamples_in_pilot=True,figure_exports=exports,
                pdf_check='PDF signatures and TrueType font-stream markers present; not a complete PDF font audit',
                not_verified='Patient independence, inclusion frames, entire-population carriage, all 500 raw report contents')
    (root/'deliverables/validation_report.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k!='figure_exports'},indent=2))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,required=True)
    verify(ap.parse_args().results)
