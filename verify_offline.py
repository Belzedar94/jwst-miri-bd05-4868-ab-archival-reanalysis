"""GO 8739. Recreate the quantitative two-event analysis without network access."""
from pathlib import Path
import os,sys,hashlib,json,re
ROOT=Path(__file__).resolve().parent

def refuse_network(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto','socket.bind'):
        raise RuntimeError('Offline replay blocked a socket operation')
sys.addaudithook(refuse_network)
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'

def unique(items):
    result={}
    for k,v in items:
        if k in result:raise ValueError('Duplicate JSON key '+k)
        result[k]=v
    return result

def reject(value):raise ValueError(str(value))

def validate_json(p):
    data=json.loads(p.read_bytes().decode('utf-8'),object_pairs_hook=unique,parse_constant=reject)
    json.dumps(data,allow_nan=False)
    return data

def digest(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def _load_manifest(path):
    rows={}
    for line in path.read_text('ascii').splitlines():
        if not line.strip():continue
        sha,name=line.split('  ',1)
        assert re.fullmatch('[a-f0-9]{64}',sha)
        assert name not in rows and (ROOT/name).resolve().is_relative_to(ROOT)
        rows[name]=sha
    return rows

def validate(outputs,complete):
    full_m=ROOT/'manifest.sha256'
    inp_m=ROOT/'inputs_manifest.sha256'
    minimal=not full_m.exists()
    manifest=inp_m if minimal else full_m
    assert manifest.exists(), 'Missing manifest file'
    rows=_load_manifest(manifest)
    manifest_names={'manifest.sha256','inputs_manifest.sha256'}
    files={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file() and p.name not in manifest_names}
    if minimal:
        if not complete:
            assert files<=rows.keys()|set(outputs)
            assert set(rows)<=files
        else:
            assert set(outputs)<=files and files==set(rows)|set(outputs)
    else:
        assert set(outputs)<=set(rows)
        assert files<=rows.keys() and set(rows)-files<=set(outputs)
        if complete:assert set(rows)==files
    for name in sorted(files):
        if not complete and name in outputs:continue
        p=ROOT/name
        if name in rows and digest(p)!=rows[name]:raise ValueError('SHA-256 mismatch '+name)
        if p.suffix=='.json':validate_json(p)
        if p.suffix not in ('.npy','.npz','.png','.fits'):
            data=p.read_bytes().decode('utf-8')
            assert '\u2013' not in data and '\u2014' not in data,name
    if inp_m.exists() and not minimal:
        inp_rows=_load_manifest(inp_m)
        for k,v in inp_rows.items():
            assert rows.get(k)==v, 'inputs_manifest mismatch '+k
    total_sz=sum((ROOT/n).stat().st_size for n in files)+sum((ROOT/m).stat().st_size for m in manifest_names if (ROOT/m).exists())
    assert total_sz<200_000_000
    return len(rows)

def produce():
    import numpy as np
    import photometry as p, timing, controls, evidence, mineral, scattering, forward, plates
    for path in (p.RES,p.FIG):Path(path).mkdir(exist_ok=True)
    print('Reprojecting the RATE data',flush=True)
    g=p.photometry()
    gate=evidence.gate_v0(g)
    audit=evidence.audit(g)
    print('Rebinned and checked',audit['integrations'],'X1DINTS integrations',flush=True)
    t=timing.run(g)
    print('Fitting optical templates and finite response',flush=True)
    lam=np.round(np.arange(4.40,13.301,.025),4)
    K,_=scattering.build_kernels(lam)
    d=mineral.run(g,lam,K)
    print('Quadrature and short-wavelength splice',flush=True)
    d['convergence']=mineral.convergence(g,lam,K,d)
    fwd=forward.run(g,lam,K,d)
    print('Refitting profiles and trends for every control',flush=True)
    c=controls.run(g,lam,K)
    e=controls.eclipse(g)
    assert c['target']['winner'].startswith('Z')
    assert all(c[k]['at_or_above']['C_ppm']==0 for k in ('overlapping','disjoint'))
    assert g['C_T1']>0 and g['C_T2']>0 and abs(g['r_corr']-c['target']['r'])<.001
    assert not gate['first_discovery_eligible']
    assert all(t['rate'][k]['lag_min']>0 and t['x1dints']['10']['exp_trim']['windows'][k]['lag_min']>0
                for k in ['wide_overlap_T1','wide_overlap_T2','narrow_overlap_T1','narrow_overlap_T2'])
    print('Rendering all plates',flush=True)
    bounds=plates.draw(g,d,t,c,audit)
    report={
        'scope':{'primary':'S · E2 · [PHYS]','conditional':'S · E1 · [PHYS]',
          'claim':'Independent open archival reanalysis of spectral contrast and chromatic timing in two transits of BD+05 4868 Ab.',
          'conditional_only':['exact Fo89','mantle origin','lattice temperature','radiation pressure as cause','spatial grain sizes'],
          'status':'internal proposal for independent verification'},
        'gate_v0':gate,'archive':audit,
        'detector':{k:g[k] for k in ['xA185','xB185','rows_12','bkg_prof','sky_left_pipe','sky_right_pipe','starA_bkg',
                  'col1617','colclean','cent','cmed','x1d_cmp','b_early']},
        'spectrum':{k:g[k] for k in ['T1','T2','J','eJ','eT','r_corr','alpha','chi_al','C_T1','C_T2','C_main','eC_main',
              'eC_pair','adj_diffs','C_v1','eC_v1','r_v1map','method_rows','controls','lag1','pair_infl','shr1','shrP','CJ','CPJ','CT','D','S']},
        'timing':t,'held_out':c,'eclipse':e,'mineral':d,'sensitivities':fwd,'plates':bounds}
    report['spectrum'].update(edges_um=p.EDGES,centers_um=p.MIDS,positive_channels=p.I11,negative_channel=p.I9,
         timing_red=p.RED,timing_blue=p.BLUE,comparison_indices=p.OOT,core_indices=p.TR,channel_fluxes=g['lcs'])
    report['detector'].update(wavelength_at_row185_um=g['wave_row'][185],median_oot_B_over_A=np.median(
        g['lcs']['B'][p.OOT]/g['lcs']['A'][p.OOT],axis=0),saturated_box_flags=np.count_nonzero(g['dq'][:,100:390,30:42]&2))
    def simplify(z):
        if isinstance(z,np.ndarray):return z.tolist()
        if isinstance(z,np.generic):return z.item()
        reject(type(z))
    out=ROOT/p.OUTPUTS[0]
    out.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False,default=simplify)+'\n',encoding='utf-8',newline='\n')
    validate_json(out)
    print('C, r',g['C_main'],g['r_corr'],flush=True)

if __name__=='__main__':
    if not __debug__ or not sys.dont_write_bytecode or os.environ.get('PYTHONHASHSEED')!='0':
        raise RuntimeError('Run Python -B -W error::RuntimeWarning with PYTHONHASHSEED=0 and assertions enabled')
    from photometry import OUTPUTS
    print('Verified inputs for',validate(OUTPUTS,False),'manifest entries',flush=True)
    produce()
    print('Verified full manifest',validate(OUTPUTS,True),flush=True)
