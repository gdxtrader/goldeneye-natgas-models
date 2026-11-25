"""GoldenEye #NATGAS model desk: gas-weighted degree days from free model data.

Models: GFS (NOAA, 0.25 deg), GEFS ensemble mean (NOAA, 0.5 deg), ECMWF IFS (0.25 deg), ECMWF AIFS single (0.25 deg).
Data: NOAA open data on AWS (noaa-gfs-bdp-pds, noaa-gefs-pds) and ECMWF open data (CC BY 4.0), 2 m temperature only,
fetched with HTTP byte ranges from each file's index. No API keys, no paid services, no AI.

Day definition: forecast "day D" = mean of 2 m temperature at D 06Z, 12Z, 18Z and D+1 00Z (~1am-7pm ET + 7pm ET),
HDD = max(0, 65F - Tmean), CDD = max(0, Tmean - 65F). GWDD = gas-weighted HDD + power-burn-weighted CDD (see data/points.json).
Normal = same weights applied to NOAA 1991-2020 daily HDD/CDD normals at the same airport stations.
"""
import json,os,sys,time,datetime as dt,urllib.request,urllib.error,concurrent.futures as cf
import numpy as np, eccodes

ROOT=os.path.dirname(os.path.abspath(__file__))
P=json.load(open(f'{ROOT}/data/points.json'))['points']
N=json.load(open(f'{ROOT}/data/normals.json'))['stations']
LAT=np.array([p['lat'] for p in P]);LON=np.array([p['lon'] for p in P])
WH=np.array([p['weight'] for p in P]);WC=np.array([p['powerWeight'] for p in P])
HIST=f'{ROOT}/history';OUT=f'{ROOT}/feed'
WINDOW=10      # headline window (days), like GasAlpha's 10-day consensus
UA={'User-Agent':'GoldenEye-natgas-model-desk/1.0 (free open-data research)'}

def http(url,rng=None,tries=4):
    for i in range(tries):
        try:
            h=dict(UA)
            if rng: h['Range']=f'bytes={rng[0]}-{rng[1]}'
            with urllib.request.urlopen(urllib.request.Request(url,headers=h),timeout=60) as r: return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403,404): return None
            time.sleep(3*(i+1))
        except Exception: time.sleep(3*(i+1))
    return None

_LM=np.load(f'{ROOT}/data/landmask_0p25.npz')
LAND=np.unpackbits(_LM['land'])[:int(_LM['ni'])*int(_LM['nj'])].reshape(int(_LM['nj']),int(_LM['ni'])).astype(bool)
def is_land(lat,lon):
    j=np.clip(np.rint((90-lat)/0.25).astype(int),0,720);i=np.rint((lon%360)/0.25).astype(int)%1440
    return LAND[j,i]
_W={}
def weights(ni,nj,la0,lo0,di,dj):
    """Per point: grid indices and bilinear weights using land cells only (avoids warm ocean cells at coastal
    airports in winter). Falls back to the nearest land cell within 3 cells, then to plain bilinear."""
    key=(ni,nj,la0,lo0,di,dj)
    if key in _W: return _W[key]
    res=[]
    for lat,lon in zip(LAT,LON):
        x=((lon-lo0)%360)/di;y=(lat-la0)/dj;x0=int(np.floor(x));y0=int(np.floor(y));fx=x-x0;fy=y-y0
        cells=[(y0,x0,(1-fx)*(1-fy)),(y0,x0+1,fx*(1-fy)),(y0+1,x0,(1-fx)*fy),(y0+1,x0+1,fx*fy)]
        cells=[(min(max(j,0),nj-1),i%ni,w) for j,i,w in cells]
        land=[(j,i,w) for j,i,w in cells if is_land(la0+j*dj,lo0+i*di)]
        if land and sum(w for *_,w in land)>1e-6: use=land
        else:
            use=None
            for r in (1,2,3):
                cand=[(abs(a)+abs(b),y0+a,x0+b) for a in range(-r,r+2) for b in range(-r,r+2)]
                cand=[(d,min(max(j,0),nj-1),i%ni) for d,j,i in cand if is_land(la0+j*dj,lo0+i*di)]
                if cand: d,j,i=min(cand);use=[(j,i,1.0)];break
            use=use or cells
        tw=sum(w for *_,w in use);res.append([(j,i,w/tw) for j,i,w in use])
    _W[key]=res;return res
def interp(msg):
    """Land-aware bilinear interpolation of a regular lat/lon GRIB message to the points; returns deg F."""
    g=lambda k:eccodes.codes_get(msg,k)
    ni,nj=g('Ni'),g('Nj');la0=g('latitudeOfFirstGridPointInDegrees');lo0=g('longitudeOfFirstGridPointInDegrees')
    di=g('iDirectionIncrementInDegrees');dj=g('jDirectionIncrementInDegrees')
    if not g('jScansPositively'): dj=-dj
    v=eccodes.codes_get_values(msg).reshape(nj,ni)
    k=np.array([sum(v[j,i]*w for j,i,w in pw) for pw in weights(ni,nj,la0,lo0,di,dj)])
    return (k-273.15)*9/5+32

def decode(buf):
    out={}
    import tempfile
    with tempfile.NamedTemporaryFile(suffix='.grib2') as t:
        t.write(buf);t.flush()
        with open(t.name,'rb') as fh:
            while True:
                m=eccodes.codes_grib_new_from_file(fh)
                if m is None: break
                try:
                    step=int(eccodes.codes_get(m,'endStep'));out[step]=interp(m)
                finally: eccodes.codes_release(m)
    return out

def steps_for(cycle_hour,max_step):
    """Forecast steps (hours) at the 06/12/18/00Z valid times for days 1..n after the run date."""
    st=[];d=1
    while True:
        day=[24*d+h-cycle_hour for h in (6,12,18,24)]
        if day[-1]>max_step: break
        st+=day;d+=1
    return st

# ---------- NOAA (AWS byte ranges) ----------
def noaa_urls(model,run):
    ymd=run.strftime('%Y%m%d');hh=run.strftime('%H')
    if model=='GFS': return lambda s:f'https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.0p25.f{s:03d}'
    return lambda s:f'https://noaa-gefs-pds.s3.amazonaws.com/gefs.{ymd}/{hh}/atmos/pgrb2ap5/geavg.t{hh}z.pgrb2a.0p50.f{s:03d}'

def noaa_field(url):
    idx=http(url+'.idx')
    if not idx: return None
    lines=idx.decode().strip().split('\n')
    for i,l in enumerate(lines):
        if ':TMP:2 m above ground:' in l:
            start=int(l.split(':')[1]);end=int(lines[i+1].split(':')[1])-1 if i+1<len(lines) else ''
            return http(url,(start,end))
    return None

def fetch_noaa(model,run,max_step=384):
    u=noaa_urls(model,run)
    if not http(u(max_step)+'.idx'): return None   # run not finished yet
    steps=steps_for(run.hour,max_step);vals={}
    with cf.ThreadPoolExecutor(8) as ex:
        for s,buf in zip(steps,ex.map(lambda s:noaa_field(u(s)),steps)):
            if not buf: return None
            vals.update({s:v for v in decode(buf).values()})
    return vals

# ---------- ECMWF open data (byte ranges from .index) ----------
def fetch_ecmwf(model,run,max_step=360):
    ymd=run.strftime('%Y%m%d');hh=run.strftime('%H')
    stream='aifs-single' if model=='AIFS' else 'ifs'
    for host in ('https://data.ecmwf.int/forecasts','https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com'):
        base=f'{host}/{ymd}/{hh}z/{stream}/0p25/oper/{ymd}{hh}0000-'
        if http(f'{base}{max_step}h-oper-fc.index'): break
    else: return None
    steps=steps_for(run.hour,max_step)
    def one(s):
        idx=http(f'{base}{s}h-oper-fc.index')
        if not idx: return None
        for l in idx.decode().splitlines():
            j=json.loads(l)
            if j.get('param')=='2t': return http(f'{base}{s}h-oper-fc.grib2',(j['_offset'],j['_offset']+j['_length']-1))
        return None
    vals={}
    with cf.ThreadPoolExecutor(8) as ex:
        for s,buf in zip(steps,ex.map(one,steps)):
            if not buf: return None
            vals.update({s:v for v in decode(buf).values()})
    return vals

MODELS={
 'GFS': dict(fetch=lambda r:fetch_noaa('GFS',r,384),cycles=(0,6,12,18),label='NOAA GFS'),
 'IFS': dict(fetch=lambda r:fetch_ecmwf('IFS',r,360),cycles=(0,12),label='ECMWF IFS'),
 'GEFS':dict(fetch=lambda r:fetch_noaa('GEFS',r,384),cycles=(0,6,12,18),label='NOAA GEFS mean'),
 'AIFS':dict(fetch=lambda r:fetch_ecmwf('AIFS',r,360),cycles=(0,6,12,18),label='ECMWF AIFS'),
}

def doy(d): return (dt.date(2024,d.month,d.day)-dt.date(2024,1,1)).days
def normal_day(d):
    j=doy(d);h=sum(w*N[p['station']]['hdd'][j] for w,p in zip(WH,P));c=sum(w*N[p['station']]['cdd'][j] for w,p in zip(WC,P))
    return round(h,2),round(c,2)

def daily(run,vals):
    days=[];d=1
    while True:
        st=[24*d+h-run.hour for h in (6,12,18,24)]
        if not all(s in vals for s in st): break
        t=np.mean([vals[s] for s in st],axis=0)
        hdd=float(np.sum(WH*np.maximum(0,65-t)));cdd=float(np.sum(WC*np.maximum(0,t-65)))
        date=(run+dt.timedelta(days=d)).date()
        days.append({'date':date.isoformat(),'hdd':round(hdd,2),'cdd':round(cdd,2),'gwdd':round(hdd+cdd,2)})
        d+=1
    return days

def hist_path(model,run): return f'{HIST}/{model}/{run:%Y%m%d%H}.json'
def load_hist(model,run):
    try: return json.load(open(hist_path(model,run)))
    except Exception: return None

def cycles_back(model,now,n=12):
    t=now.replace(minute=0,second=0,microsecond=0);t-=dt.timedelta(hours=t.hour%6);out=[]
    while len(out)<n:
        if t.hour in MODELS[model]['cycles']: out.append(t)
        t-=dt.timedelta(hours=6)
    return out

def total(days,dates):
    m={d['date']:d['gwdd'] for d in days}
    return round(sum(m[x] for x in dates),1) if all(x in m for x in dates) else None

def compute_run(model,run,log):
    h=load_hist(model,run)
    if h: return h
    t0=time.time();vals=MODELS[model]['fetch'](run)
    if vals is None: log.append(f'{model} {run:%d %HZ} not available');return None
    rec={'model':model,'run':run.strftime('%Y-%m-%dT%HZ'),'runUTC':run.isoformat().replace('+00:00','Z'),'computedUTC':dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z'),'days':daily(run,vals)}
    os.makedirs(f'{HIST}/{model}',exist_ok=True);json.dump(rec,open(hist_path(model,run),'w'))
    log.append(f'{model} {run:%d %HZ} computed in {time.time()-t0:.0f}s ({len(rec["days"])} days)')
    return rec

def newest_run(model,now,log):
    for run in cycles_back(model,now,6):
        if now-run<dt.timedelta(hours=3,minutes=20): continue   # models need ~3.5-5h to publish
        rec=compute_run(model,run,log)
        if rec: return rec
    return None

def main():
    now=dt.datetime.now(dt.timezone.utc);log=[]
    recs={m:newest_run(m,now,log) for m in MODELS}
    have=[r for r in recs.values() if r]
    if not have: print('\n'.join(log));return 1
    start=max(r['days'][0]['date'] for r in have)
    dates=[(dt.date.fromisoformat(start)+dt.timedelta(days=i)).isoformat() for i in range(WINDOW)]
    nh=[normal_day(dt.date.fromisoformat(x)) for x in dates];norm=round(sum(h+c for h,c in nh),1)
    models=[]
    for m,rec in recs.items():
        if not rec: continue
        run=dt.datetime.fromisoformat(rec['runUTC'].replace('Z','+00:00'))
        cur=total(rec['days'],dates)
        prev=None
        for pr in cycles_back(m,run-dt.timedelta(hours=1),2):   # previous published cycle(s) of this model
            p=compute_run(m,pr,log)
            if p and total(p['days'],dates) is not None: prev=p;break
        same=load_hist(m,run-dt.timedelta(hours=24)) or compute_run(m,run-dt.timedelta(hours=24),log)
        sameT=total(same['days'],dates) if same else None
        models.append({'id':m,'label':MODELS[m]['label'],'run':rec['run'],'runUTC':rec['runUTC'],'computedUTC':rec['computedUTC'],
            'gwdd':cur,'vsNormal':round(cur-norm,1) if cur is not None else None,
            'prevRun':prev['run'] if prev else None,'change':round(cur-total(prev['days'],dates),1) if prev and cur is not None else None,
            'sameCycleRun':same['run'] if sameT is not None else None,'changeSameCycle':round(cur-sameT,1) if sameT is not None and cur is not None else None,
            'horizonDays':len(rec['days']),'horizonEnd':rec['days'][-1]['date'],
            'days':rec['days']})
    models.sort(key=lambda x:list(MODELS).index(x['id']))
    ok=len(models)==4 and all(x['gwdd'] is not None for x in models)
    cons=None
    if ok:
        g=round(sum(x['gwdd'] for x in models)/4,1)
        ch=[x['change'] for x in models if x['change'] is not None]
        cons={'gwdd':g,'normal':norm,'vsNormal':round(g-norm,1),'change':round(sum(ch)/len(ch),1) if len(ch)==4 else None,'runs':{x['id']:x['run'] for x in models}}
    out={'ok':ok,'schema':1,'source':'GoldenEye model desk','generatedUTC':now.isoformat(timespec='seconds').replace('+00:00','Z'),
        'latestRunUTC':max((x['runUTC'] for x in models),default=None),'windowDays':WINDOW,'window':[dates[0],dates[-1]],'normal':norm,'normalLabel':'NOAA 1991–2020 normal','models':models,'consensus':cons,
        'method':{'gwdd':'Gas-weighted HDD (EIA residential+commercial gas use by state) + power-burn-weighted CDD (EIA gas to electric power by state), 65F base, 65 U.S. airport points.',
                  'day':'Daily mean of 06Z/12Z/18Z/00Z 2 m temperature.','normal':'NOAA 1991-2020 daily normals at the same stations, same weights.',
                  'data':'NOAA GFS/GEFS (AWS Open Data) and ECMWF IFS/AIFS open data (CC BY 4.0).'},'log':log}
    os.makedirs(OUT,exist_ok=True)
    json.dump(out,open(f'{OUT}/natgas-models.json','w'),separators=(',',':'))
    # keep history small: last 12 runs per model
    for m in MODELS:
        d=f'{HIST}/{m}'
        if os.path.isdir(d):
            for f in sorted(os.listdir(d))[:-12]: os.remove(f'{d}/{f}')
    print('\n'.join(log));print(json.dumps({k:out[k] for k in ('ok','latestRunUTC','consensus')}))
    for x in models: print(x['id'],x['run'],x['gwdd'],'chg',x['change'],'vsN',x['vsNormal'])
    return 0 if models else 1

if __name__=='__main__': sys.exit(main())
