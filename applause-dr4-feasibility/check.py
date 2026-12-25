import hashlib
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode
import xml.etree.ElementTree as ET

BASE = 'https://www.plate-archive.org/tap/sync'
OUT = Path(__file__).parent
QUERY = """SELECT TOP 15000 p.plate_id,p.archive_id,p.telescope,p.ota_aperture,p.filter,p.emulsion,p.numexp,x.exposure_id,x.date_orig_start,x.ut_start,x.jd_start,x.exptime,x.ra_icrs,x.dec_icrs,x.flag_time,x.flag_coord
FROM applause_dr4.plate p JOIN applause_dr4.exposure x ON p.plate_id=x.plate_id
WHERE x.jd_start<2436115.5 AND x.exptime>=1800 AND p.ota_aperture>=0.8 AND p.method_code=1 AND p.numexp=1 AND x.ra_icrs IS NOT NULL AND x.dec_icrs IS NOT NULL
ORDER BY p.plate_id"""
def query(text, name):
    with urlopen(BASE+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',QUERY=text)), timeout=25) as res:
        payload=res.read(10_000_001)
    assert len(payload)<=10_000_000
    root=ET.fromstring(payload)
    status=[i.get('value') for i in root.findall('.//{*}INFO') if i.get('name')=='QUERY_STATUS']
    assert status and all(v=='OK' for v in status), status
    fields=[f.get('name') for f in root.findall('.//{*}TABLE/{*}FIELD')]
    rows=[dict(zip(fields,[(c.text or '').strip() for c in row])) for row in root.findall('.//{*}TR')]
    OUT.joinpath(name+'.xml').write_bytes(payload)
    print(name,len(payload),hashlib.sha256(payload).hexdigest(),len(rows))
    return rows
if __name__=='__main__':
    from collections import Counter
    rows=query(QUERY,'exposures')
    print(Counter((r['archive_id'],r['telescope'],r['ota_aperture'],r['flag_time']) for r in rows))
    print(rows[:2])
