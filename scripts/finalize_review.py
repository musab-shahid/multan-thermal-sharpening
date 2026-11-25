"""Combine acquisition QA, dated rainfall and visual judgements into the frozen analysis manifest."""

import csv
import json
from collections import Counter
from datetime import date, timedelta
from pathlib import Path

REVIEW = Path(__file__).resolve().parents[1] / 'review'


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def summarize_pair(row, note, source):
    day = row['landsat_date']
    evidence = json.loads((REVIEW/'ee_checks'/f'{day}.json').read_text())
    if any(evidence[k] != row[k] for k in ('landsat_stac_id', 'sentinel_stac_id')):
        raise ValueError(f'Acquisition mismatch on {day}')
    counts = evidence['grid_counts']
    overlap = 100 * counts['joint'] / counts['aoi']
    first, last = sorted(map(date.fromisoformat, [day, row['sentinel_date']]))
    expected = [(first + timedelta(days=i)).isoformat() for i in range((last - first).days + 1)]
    daily = evidence['rain']
    complete = ([d['date'] for d in daily] == expected and all(d.get('precipitation_count', 0) > 0 and
                d.get('precipitation_mean') is not None and d.get('precipitation_max') is not None for d in daily))
    peaks = [d['precipitation_max'] for d in daily if d.get('precipitation_max') is not None]
    means = [d['precipitation_mean'] for d in daily if d.get('precipitation_mean') is not None]
    wet = [d['date'] for d in daily if d.get('precipitation_max') is not None and d['precipitation_max'] > 0]
    visual = note['visual_decision']
    if visual not in {'pass', 'hold', 'exclude'}:
        raise ValueError(f'Unrecognized visual judgement for {day}')
    decision = 'retain' if visual == 'pass' else visual
    reasons = []
    if overlap < 80:
        decision = 'exclude'
        reasons.append('Earth Engine joint coverage below 80%')
    if visual != 'pass':
        reasons.append(note['visual_note'])
    if not complete or (wet and first != last):
        if decision == 'retain':
            decision = 'hold'
        reasons.append('Daily rainfall record incomplete' if not complete else 'Rain within the inclusive multi-day window')
    elif wet:
        reasons.append('Same-day rainfall timing unresolved. See acquisition gap and visual notes')
    if not reasons:
        reasons.append('Passes coverage, visual and rainfall screens')
    return dict(landsat_date=day, sentinel_date=row['sentinel_date'], season=row['season'], rank=int(row['rank']),
                decision=decision, selection='unused', gap_days=int(row['gap_days']),
                gap_hours=source['gap_hours_s2_minus_landsat'], ee_joint_pct=round(overlap, 3),
                public_joint_pct=row['joint_usable_pct'], visual_decision=visual, visual_note=note['visual_note'],
                chirps_days_expected=len(expected), chirps_days_observed=len(daily),
                chirps_wet_dates='|'.join(wet), highest_daily_aoi_mean_mm=max(means, default=None),
                highest_daily_cell_mm=max(peaks, default=None),
                field_irrigation='unknown', decision_reason=' | '.join(reasons),
                landsat_ee_id=evidence['landsat_ee_id'], sentinel_ee_id=evidence['sentinel_ee_id'])


def main():
    rows = read_csv(REVIEW/'mask_coverage.csv')
    visual_rows = read_csv(REVIEW/'visual_notes.csv')
    notes = {n['landsat_date']: n for n in visual_rows}
    source = {r['landsat_date']: r for r in read_csv(REVIEW.parent/'inventory/candidate_pairs.csv')}
    days = [r['landsat_date'] for r in rows]
    if len(days) != len(set(days)) or len(notes) != len(visual_rows) or set(days) != set(notes):
        raise ValueError('Visual and coverage records must match one to one')
    records = [summarize_pair(r, notes[r['landsat_date']], source[r['landsat_date']]) for r in rows]
    selected = Counter()
    for rec in sorted(records, key=lambda r: r['rank']):
        if rec['decision'] == 'retain':
            group = (rec['landsat_date'][:4], rec['season'])
            rec['selection'] = 'primary' if selected[group] < 2 else 'reserve'
            selected[group] += 1
    out = REVIEW/'scene_review.csv'
    with out.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(sorted(records, key=lambda r: r['landsat_date']))
    print(len(records), 'reviewed;', dict(Counter(r['decision'] for r in records)), dict(Counter(r['selection'] for r in records)))


if __name__ == '__main__':
    main()
