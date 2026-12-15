"""Derive identity, archive coverage and prior disclosure from the frozen source records."""
from pathlib import Path
import json,csv,io,re,hashlib
import numpy as np
from astropy.io import fits
from photometry import (GAIA_A,GAIA_B,TIC_A,RAW,mjd_to_iso,sha256,EDGES,NCH,P_ORB,T0_MINLIGHT,T0_CONJ_OBERG)
from tools.extract_x1dints_compact import collapse, CHANNELS

root=Path(RAW)
def read(name):return json.loads((root/'priority_evidence'/name).read_bytes())
def csvrows(rec):
    assert rec['status']==200
    assert hashlib.sha256(rec['csv'].encode('utf-8')).hexdigest()==rec['sha256']
    return list(csv.DictReader(io.StringIO(rec['csv'])))

def identity(records, g):
    ga={d['source_id']:d for d in csvrows(read('gaia.json'))}
    cone={d['source_id']:d for d in csvrows(records['cone'])}
    si={d['id']:d for d in csvrows(read('simbad_tap.json'))}
    assert ga==cone and set(ga)=={GAIA_A,GAIA_B}
    assert si['TIC '+TIC_A]['main_id']==si['Gaia DR3 '+GAIA_A]['main_id']
    assert si['Gaia DR3 '+GAIA_A]['main_id']+'B'==si['Gaia DR3 '+GAIA_B]['main_id']
    assert float(ga[GAIA_A]['phot_g_mean_mag'])<float(ga[GAIA_B]['phot_g_mean_mag'])
    def place(s,t):
        row=ga[s]
        return np.array([float(row['ra'])+float(row['pmra'])*(t-2016)/3.6e6/np.cos(np.deg2rad(float(row['dec']))),
                         float(row['dec'])+float(row['pmdec'])*(t-2016)/3.6e6])
    def sep(a,b):
        return np.linalg.norm((a-b)*[np.cos(np.deg2rad(a[1])),1])*3600
    check={}
    for s,k in ga.items():
        d=si['Gaia DR3 '+s]
        eq=sep(place(s,2000),np.array([float(d['ra']),float(d['dec'])]))
        assert eq<.1
        check[s]=dict(main_id=d['main_id'],G=float(k['phot_g_mean_mag']),residual_arcsec_at_2000=eq,gaia=k)
    hdr=g['xprov']['segment0_header_keywords']
    visit=2000+(np.mean(g['bjd'])-2451545)/365.25
    offset=sep(place(GAIA_A,visit),np.array([hdr['PRIMARY.TARG_RA'],hdr['PRIMARY.TARG_DEC']]))
    assert offset<.3
    return dict(components=check,A=GAIA_A,B=GAIA_B,TIC=TIC_A,
        separation_arcsec_at_2016=sep(place(GAIA_A,2016),place(GAIA_B,2016)),
        separation_arcsec_visit_linear_pm=sep(place(GAIA_A,visit),place(GAIA_B,visit)),
        offset_A_to_header_arcsec=offset,cone_recovered=sorted(cone))

def gate_v0(g):
    s=read('pages.json')
    prev=read('prior_disclosures_live_check.json')['sources']
    def terms(k,i):return {t.lower() for t in s[k]['pages'][str(i)]['terms']}
    reports=[]
    for src,kind in zip(prev,['Talk','cs23','CV'],strict=True):
        assert src['http_status']==s[kind]['status']==200
        assert src['sha256']==s[kind]['sha256'] and all(src['phrase_check'].values())
        pgs=s[kind]['pages']
        reports.append(dict(url=src['url'],pages=list(pgs),sha256=src['sha256'],
                            checked=src['fetched_utc'],matched=[x for page in pgs.values() for x in page['terms']]))
    proposal=terms('stsci',1)
    assert {'marc teng yen hon','nick tusay','copi','8739','miri'}<=proposal
    assert {'nick tusay','8739','miri'}<=terms('CV',1) and {'aastcs: 11','bd+05 4868','march 2026'}<=terms('CV',4)
    for paper_id,keys in [('2501.05431',[GAIA_A,GAIA_B,str(P_ORB),str(round(T0_MINLIGHT-2457000,4))]),
                          ('2612.17542',[str(T0_CONJ_OBERG),'minimum light','conjunction'])]:
        assert all(s[paper_id]['term_count'][key] for key in keys)
    books=[{'marc hon','bd+05 4868','miri','two transits','grain sizes','mid-infrared feature'}<=terms('Talk',119),
           {'nick tusay','c408','bd+05 4868'}<=terms('cs23',32) and
           {'october 2025','miri','2 transits','preliminary results','extinction models'}<=terms('cs23',33)]
    assert all(books)
    sky=read('skydex.json')
    pages=sky['open_pages']
    assert all(x['status']==200 for x in pages) and len(pages[-1]['rows'])<100
    prs=[e for q in pages for e in q['rows']]
    assert len({e['number'] for e in prs})==len(prs)
    hits=[e['number'] for e in prs if re.search(sky['pattern'],e['title']+' '+e['body'],re.I)]
    zen=read('zenodo.json')
    assert all(q.get('status')==200 for q in zen['queries'])
    idx=read('indices.json')
    team=read('team.json')
    cv=read('hon_cv.json')
    return {'first_discovery_eligible':not any(books),'prior_result_books':sum(books),'documents':reports,
        'proposal_terms':sorted(proposal),'Hon_CV_pages_checked':len(cv['pages']),
        'team_pages':[{k:v for k,v in m.items() if k in ('url','status','tokens')} for m in team],
        'references':{k:s[k] for k in ('2501.05431','2612.17542')},
        'indices_screened_titles':{k:len(e['titles']) for k,e in idx.items()},
        'zenodo':{q['params']['q']:[e['id'] for e in q['records']] for q in zen['queries']},
        'zip_matches':{k:e.get('hit_count') for k,e in zen['files'].items() if k.endswith('.zip')},
        'skydex':dict(snapshot=sky['upstream_main'],paths=sky['n_findings_paths'],merged=sky['merged'],
                      open_pages=[len(q['rows']) for q in pages],matching_open_prs=hits,
                      first_light_status=sky['first_light'].get('status'),first_light_matches=sky['first_light'].get('hits')),
        'identification':identity(s,g)}

def audit(g):
    e=read('archives.json')
    ref=read('pages.json')['pipeline']
    assert all(t.endswith('+ 1') for t in ref['line_numbers'].values())
    for record in ref['reference_files']:
        assert sha256(root/record['url'].split('/')[-1])==record['sha256']
    mats=e['materials']
    for rec in mats:
        p,=list((root/'optical_constants').rglob(rec['file']))
        assert sha256(p)==rec['sha256']
    products={t['productFilename']:t for t in e['products']}
    sci,=[t for t in e['associations'] if '-o001' in t['obs_id']]
    assert all(r['dataRights']=='PUBLIC' and r['status']==200 for r in products.values())
    assert len(products)==len(g['rate_files'])+len(g['bkg_files'])+len(g['xprov']['sources'])+1
    for name in [*g['rate_files'],*g['bkg_files'],*root.glob('*.ecsv')]:
        assert products[Path(name).name]['sha256']==sha256(name)
    x=root/'x1dints_compact'
    prov=g['xprov']
    h=prov['segment0_header_keywords']
    ap,=[a for a in json.loads((root/h['PRIMARY.R_EXTR1D'].split('/')[-1]).read_bytes())['apertures'] if a['id']=='MIR_LRS-SLITLESS']
    strips=np.array(ap['bkg_coeff']).reshape(-1,2)+[.5,-.5]
    assert np.array_equal(strips,[[10,17],[54,61]]) and ap['bkg_fit']=='median'
    with fits.open(root/h['PRIMARY.R_SPCWCS'].split('/')[-1]) as c:
        pos=c[1].data.field(1)+c[0].header['IMYSLTL']-h['PRIMARY.SUBSTRT2']
        wavelength=c[1].data.field(2)
        assert np.all(np.diff(wavelength)>0)
        def delta(w):
            rows=np.flatnonzero((w>=EDGES[0])&(w<EDGES[-1]))
            return np.interp(w[rows],wavelength,pos)-rows
        correct=delta(g['wave_row'])
        shifted=delta(g['wave_row_v1'])
        assert abs(np.median(correct))<.1 and abs(np.median(shifted))>.8
    with np.load(x/'x1d_rows.npz',allow_pickle=False) as z:
        ww,spans,cards,digests,idx,f,bit=[z[k] for k in ['waves','span','cards','sha256','idx','flux','bit0']]
    m=ww[0]
    assert np.array_equal(m,g['wave_row'][7:395]) and m.size==395-8+1
    assert (cards==[ap['xstart']+1,ap['xstop']+1,g['ystr'],g['ystp']]).all()
    assert np.all(np.diff(ww,axis=1)<0)
    assert np.array_equal(idx,np.flatnonzero((m>=EDGES[0])&(m<EDGES[-1])))
    assert np.max(np.abs(ww-m))==prov['max_wavelength_drift_between_segments_um']
    for lo,hi in CHANNELS:
        assert (((ww>=lo)&(ww<hi))==((m>=lo)&(m<hi))).all()
    integ=np.load(x/'x1dints_integration_number.npy')
    utc=np.load(x/'x1dints_mjd_utc.npy')
    assert np.max(abs(utc-g['mjd_utc']))<1e-8 and np.max(abs(g['xbjd']-g['bjd']))<1e-8
    mask=(bit==0)&np.isfinite(f)
    valid=[]
    for j,(a,b) in enumerate(g['cuts']):
        src=prov['sources'][j]
        assert src['sha256']==str(digests[j])==products[src['file']]['sha256']
        assert src['file'].replace('x1dints','rate')==Path(g['rate_files'][j]).name
        hdr=fits.getheader(g['rate_files'][j])
        assert (spans[j]==[hdr['INTSTART'],hdr['INTEND'],hdr['SUBSTRT2'],int(hdr['PROGRAM'])]).all()
        assert np.array_equal(integ[a:b],np.arange(hdr['INTSTART'],hdr['INTEND']+1))
        assert np.all(g['xseg'][a:b]==j) and src['n_integrations']==b-a
        good=mask[a:b].mean(0)>.97
        valid.append(good)
        if j:assert np.array_equal(good,valid[0])
        F=np.where(mask[a:b],f[a:b],np.nan)
        for k,(lo,hi) in enumerate(CHANNELS):
            use=(ww[j,idx]>=lo)&(ww[j,idx]<hi)&good
            assert np.any(use)
            measured=collapse(F,use)
            assert np.array_equal(measured,g['xF'][a:b,k],equal_nan=True)
    miss=np.argwhere(~np.isfinite(g['xF']))
    bk=np.load(x/'x1dints_channel_background.npy')
    assert np.nanmedian(np.abs(bk))>0.
    return dict(GO=h['PRIMARY.PROGRAM'],PI=sci['proposal_pi'],public_products=len(products),
        release_UTC=mjd_to_iso(sci['t_obs_release']),midpoints_UTC=[mjd_to_iso(v) for v in utc[[0,-1]]],
        BJD_TDB=g['bjd'][[0,-1]],duration_hours=np.ptp(g['bjd'])*24,integrations=len(utc),
        cadence_seconds=np.median(np.diff(g['bjd']))*86400,exposures=len(set(Path(x).name.split('-seg')[0] for x in g['rate_files'])),
        rate_segments=len(g['cuts']),background_files=len(g['bkg_files']),materials=len(mats),
        wavelength_header_one_based=cards[0,2:],python_slice=[int(cards[0,2]-1),int(cards[0,3])],
        pipeline=ref,source_columns_0=[ap['xstart'],ap['xstop']],pipeline_sky_columns_0=strips.astype(int),
        fit=ap['bkg_fit'],background_column_median_abs=np.nanmedian(np.abs(bk)),
        median_CRDS_offset_pixels=np.median(correct),median_wrong_CRDS_offset_pixels=np.median(shifted),
        max_wavelength_range_um=np.ptp(ww,0).max(),X1DINTS_segments_recollapsed=len(valid),
        X1DINTS_channels=len(CHANNELS),X1DINTS_in_band_rows=len(idx),X1DINTS_good_rows=valid[0].sum(),
        missing_flux_cells_integration_channel_zero_based=miss,missing_background_cells=(~np.isfinite(bk)).sum(),
        max_UTC_difference_s=np.max(abs(utc-g['mjd_utc']))*86400,max_TDB_difference_s=np.max(abs(g['xbjd']-g['bjd']))*86400)
