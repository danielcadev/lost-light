"""Catalog-only feasibility screen. No image retrieval or transient analysis."""
import csv
from datetime import datetime
from itertools import combinations
from math import acos, cos, degrees, radians, sin
from check import ET, OUT, QUERY, query


def read_catalog(name, sql):
    path = OUT / (name + '.xml')
    if not path.exists():
        return query(sql, name)
    root = ET.parse(path)
    fields = [field.get('name') for field in root.findall('.//{*}TABLE/{*}FIELD')]
    return [dict(zip(fields, [(cell.text or '').strip() for cell in row]))
            for row in root.findall('.//{*}TR')]


def separation(a, b):
    ra1, dec1, ra2, dec2 = (radians(float(row[key])) for row in (a, b)
                            for key in ('ra_icrs', 'dec_icrs'))
    cosine = sin(dec1) * sin(dec2) + cos(dec1) * cos(dec2) * cos(ra1 - ra2)
    return degrees(acos(max(-1, min(1, cosine))))


plates = read_catalog('exposures', QUERY)
ids = ','.join(row['plate_id'] for row in plates)
scans = read_catalog('scan-metadata', f'''SELECT TOP 2000 plate_id,scan_id,filename_scan,file_size,pixel_size1
FROM applause_dr4.scan WHERE plate_id IN ({ids}) ORDER BY plate_id,scan_id''')
scan_by_id = {row['scan_id']: row for row in scans if row['filename_scan']}
solutions = read_catalog('solution-metadata', f'''SELECT TOP 2000 plate_id,scan_id,solution_id,ra_icrs,dec_icrs,fov1,fov2,stc_polygon
FROM applause_dr4.solution WHERE plate_id IN ({ids}) ORDER BY plate_id,scan_id,solution_id''')
by_plate = {}
for row in solutions:
    if row['scan_id'] in scan_by_id and row['stc_polygon'] and all(row[k] for k in ('ra_icrs','dec_icrs','fov1','fov2')):
        by_plate.setdefault(row['plate_id'], []).append(row)

pairs = []
for a, b in combinations(plates, 2):
    if not a['date_orig_start'] or (a['archive_id'], a['date_orig_start']) != (b['archive_id'], b['date_orig_start']):
        continue
    if not (a['ut_start'] and b['ut_start']):
        continue
    if a['ut_start'] > b['ut_start']:
        a,b = b,a
    gap = (datetime.fromisoformat(b['ut_start'])-datetime.fromisoformat(a['ut_start'])).total_seconds()
    if not (float(a['exptime']) <= gap <= 12*3600) or separation(a,b)>0.5:
        continue
    compatible = [(first,second) for first in by_plate.get(a['plate_id'], [])
                  for second in by_plate.get(b['plate_id'], [])
                  if separation(first,second)<=0.5]
    first,second = min(compatible, key=lambda pair: separation(*pair), default=({},{}))
    pairs.append(dict(archive=a['archive_id'], evening=a['date_orig_start'],
                      first_plate=a['plate_id'], second_plate=b['plate_id'],
                      first_utc=a['ut_start'], second_utc=b['ut_start'],
                      first_exposure_sec=a['exptime'], second_exposure_sec=b['exptime'],
                      first_filter=a['filter'], second_filter=b['filter'],
                      first_emulsion=a['emulsion'], second_emulsion=b['emulsion'],
                      first_scan=first.get('scan_id',''), second_scan=second.get('scan_id',''),
                      first_solution=first.get('solution_id',''), second_solution=second.get('solution_id',''),
                      center_separation_deg=round(separation(first,second),6) if first else '',
                      first_scan_catalog_bytes=scan_by_id.get(first.get('scan_id'),{}).get('file_size',''),
                      second_scan_catalog_bytes=scan_by_id.get(second.get('scan_id'),{}).get('file_size','')))
pairs.sort(key=lambda row: (row['archive'],row['evening'],row['first_plate'],row['second_plate']))
if pairs:
    with (OUT/'candidate-pairs.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=pairs[0])
        writer.writeheader()
        writer.writerows(pairs)
solved=[p for p in pairs if p['first_scan']]
print('input plates:',len(plates),'pointing pairs:',len(pairs),'with scans and WCS:',len(solved),
      'distinct nights:',len({(p['archive'],p['evening']) for p in solved}),
      'distinct plates:',len({p[k] for p in solved for k in ('first_plate','second_plate')}))
for p in solved:
    print(p['archive'],p['evening'],p['first_plate'],p['second_plate'],p['first_filter'],p['second_filter'],
          p['first_emulsion'],p['second_emulsion'],p['center_separation_deg'])
