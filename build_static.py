"""One-time builder: data/points.json (lat/lon + gas weights) and data/normals.json (NOAA 1991-2020 daily HDD/CDD normals).
Run locally or in CI; outputs are committed so the scheduled job never needs NCEI."""
import json,csv,io,urllib.request,sys,os,time
def get(url,cache):
    if os.path.exists(cache): return open(cache).read()
    for i in range(6):
        try:
            t=urllib.request.urlopen(url,timeout=60).read().decode(); open(cache,'w').write(t); return t
        except Exception as e: print('retry',url,e,flush=True); time.sleep(5*(i+1))
    raise SystemExit('failed '+url)
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'data'))
from points import POINTS
E=json.load(open('data/eia_by_state.json'));eia=E['rescom_mmcf'];pw=E['power_mmcf']
tot=sum(eia[s] for s in POINTS);ptot=sum(pw.get(s,0) for s in POINTS)
pts=[];normals={}
for state,lst in POINTS.items():
    for name,sid,frac in lst:
        url=f'https://www.ncei.noaa.gov/data/normals-daily/1991-2020/access/{sid}.csv'
        rows=list(csv.DictReader(io.StringIO(get(url,f'/tmp/ncei/{sid}.csv'))))
        r0=rows[0]
        h=[];c=[]
        for r in sorted(rows,key=lambda r:r['DATE']):
            h.append(float(r['DLY-HTDD-NORMAL']));c.append(float(r['DLY-CLDD-NORMAL']))
        assert len(h)==366,(sid,len(h))
        normals[sid]={'hdd':h,'cdd':c}
        pts.append({'name':name,'state':state,'station':sid,'lat':float(r0['LATITUDE']),'lon':float(r0['LONGITUDE']),'weight':round(eia[state]*frac/tot,6),'powerWeight':round(pw.get(state,0)*frac/ptot,6)})
        print(name,sid,r0['LATITUDE'],r0['LONGITUDE'],flush=True)
json.dump({'method':'HDD weight = state share of 2021-2025 avg EIA residential+commercial gas deliveries; CDD weight = state share of gas delivered to electric power (power burn). Each state split across representative airport points.','points':pts},open('data/points.json','w'),indent=1)
json.dump({'source':'NOAA NCEI U.S. Climate Normals 1991-2020, daily DLY-HTDD-NORMAL / DLY-CLDD-NORMAL (base 65F), 366 values, index 0 = Jan 1, includes Feb 29 (use leap-year day-of-year index)','stations':normals},open('data/normals.json','w'))
print(len(pts),'points; weight sum',sum(p['weight'] for p in pts))
