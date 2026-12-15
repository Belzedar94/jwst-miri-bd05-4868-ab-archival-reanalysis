"""Convolved library comparisons. All losses are descriptive and conditional."""
from collections import Counter
import itertools
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, nnls, lsq_linear
from photometry import (lw_cov,sym_white,A_GRID,OOT,TR,MIDS,EDGES,NCH,BLUE,RED,
                        T_STAR,lognormal_templates,contrast,two_band)
from scattering import (response_matrix,build_kernels,load_nk,species_library,m_on_grid,
                        dhs,coated,mie_solid)
from timing import timing

def family(k):
    if k.startswith('Z'):return 'San_Carlos'
    if k.startswith(('Fo','Fayalite')):return 'other_crystalline_olivine'
    return 'no_crystalline_olivine'

def squared(x):return float(x@x)
def one(Y,y):
    norm=(Y*Y).sum(1)
    w=np.maximum(Y@y,0.)/norm
    return ((Y*w[:,None]-y)**2).sum(1),w

def two(A,b):
    # All pairs, with optimal nonnegative boundary solution if the interior optimum is infeasible.
    D=A@A.T
    c=A@b
    u=np.diag(D)
    det=u[:,None]*u[None,:]-D**2
    valid=det>1.e-12*u[:,None]*u[None,:]
    coef=(c[:,None]*u[None,:]-D*c[None,:])/np.where(valid,det,1.)
    pos=valid&(coef>=0.)&(coef.T>=0.)
    loss1,amp=one(A,b)
    better=loss1[:,None]<=loss1[None,:]
    a=np.where(pos,coef,np.where(better,amp[:,None],0.))
    h=np.where(pos,coef.T,np.where(better,0.,amp[None,:]))
    chi=b@b-c[:,None]*a-c[None,:]*h
    return chi,a,h

I,J=np.triu_indices(len(A_GRID),4)
I,J=I[I<=16],J[I<=16]

def pair(T,y,W,detail=False):
    a=T@W;b=y@W
    C,p,q=two(np.vstack([a,np.ones(len(y))@W]),b)
    vals=C[I,J]
    j=vals.argmin()
    i,h=int(I[j]),int(J[j])
    p1,p2=p[i,h],q[i,h]
    pred=T[i]*p1+T[h]*p2
    chi=squared((y-pred)@W)
    assert abs(chi-vals[j])<1.e-4
    idx=int(C[:-1,-1].argmin())
    loss,samp=one(a,b); best=loss.argmin()
    res=dict(chi2=chi,radii_um=A_GRID[[i,h]],weights=[p1,p2],single_chi2=loss[best],single_radius_um=A_GRID[best],
             gray_plus_one_chi2=C[idx,-1],gray_plus_one_radius_um=A_GRID[idx],
             gray_floor_ppm=q[idx,-1],gray_plus_one_amplitude=p[idx,-1])
    if detail:
        res.update(model_ppm=pred,residual_ppm=y-pred,sym_white_residual=(y-pred)@W)
    return res

def gray(y,W):
    return one(np.ones((1,len(y)))@W,y@W)[0][0]

def losses(T,y,C,detail=False):
    W=sym_white(C)
    results={k:pair(v,y,W,detail) for k,v in T.items()}
    keys=sorted(results,key=lambda k:results[k]['chi2'])
    best={cat:next(k for k in keys if family(k)==cat) for cat in sorted(set(map(family,T)))}
    powlaw=(MIDS[-len(y):][None]/10.)**np.linspace(-8.,8.,321)[:,None]
    return dict(models=results,best=best,first=keys[0],gray_chi2=gray(y,W),
              best_power_law_chi2=one(powlaw@W,y@W)[0].min(),nominal_bimodal_dof=len(y)-4)

def populations(T):
    return dict(all=list(T),Z_only=[k for k in T if k.startswith('Z')],
                no_Z=[k for k in T if not k.startswith('Z')],
                no_crystalline_olivine=[k for k in T if family(k)=='no_crystalline_olivine'],
                no_crystals_simple=[k for k in T if k.startswith(('Am','SiC'))])

def assemble(T,keys):
    tags=[(k,i) for k in keys for i in range(len(T[k]))]
    A=np.vstack([T[k] for k in keys])
    return tags,A/A.mean(1)[:,None]

def solve(A,y,W):
    H=A@W;b=y@W
    scale=np.linalg.norm(H,axis=1)
    B=(H/scale[:,None]).T
    try:
        w,rn=nnls(B,b,maxiter=10*len(A))
    except RuntimeError:
        w=lsq_linear(B,b,bounds=(0,np.inf),method='bvls',tol=1.e-11).x
    grad=B.T@(B@w-b)
    assert grad.min()>-5.e-5 and (w>=0).all()
    return w/scale,grad.min()

def mixture(T,y,W,keys,pair_only=False):
    tags,A=assemble(T,keys)
    if pair_only:
        loss,p,q=two(A@W,y@W)
        i,j=np.unravel_index(np.argmin(np.triu(loss,1)+np.tril(np.ones_like(loss)*1.e20)),loss.shape)
        weights=np.zeros(len(A));weights[i]=p[i,j];weights[j]=q[i,j]
        gap=None
    else:
        weights,gap=solve(A,y,W)
    pred=weights@A
    return dict(chi2=squared((y-pred)@W),model_ppm=pred,kkt_min=gap,
                terms=[dict(key=tags[j][0],radius_um=A_GRID[tags[j][1]],mean_ppm=weights[j]) for j in np.flatnonzero(weights>1.e-7)])

def cv(T,g):
    W=sym_white(g['CT'])
    out={}
    for train,test in [('T1','T2'),('T2','T1')]:
        u,v=g[train],g[test]
        ans={}
        for pop,keys in populations(T).items():
            m=mixture(T,u,W,keys)
            z=m['model_ppm']
            scale=max(0.,((z@W)@(v@W))/squared(z@W))
            ans[pop]=dict(training=m,test_chi2_fixed=squared((v-z)@W),
                          scale=scale,test_chi2_scale_only=squared((v-scale*z)@W))
        out[train+'_to_'+test]=ans
    return out

def project(K,lam,M,offset=0.,temperature=None,finite_disk=False):
    out={}
    for key,(ext,absorb,disk) in K.items():
        v=disk if finite_disk else ext
        if temperature:
            v=v-absorb*np.expm1(14387.76877/lam/T_STAR)/np.expm1(14387.76877/lam/temperature)
        if offset:
            v=np.stack([np.interp(lam-offset,lam,row) for row in v])
        out[key]=lognormal_templates(v@M.T)
    return out

def global_shift(K,lam,M,y,C):
    W=sym_white(C)
    ret=[]
    for d in (-.10,-.06,-.03,-.01,0.,.01,.03,.06,.10):
        T=project(K,lam,M,d)
        runs=losses(T,y,C)
        rivals=populations(T)['no_crystalline_olivine']
        mix=mixture(T,y,W,rivals)
        ret.append(dict(shift_um=d,chi2={k:m['chi2'] for k,m in runs['models'].items()},
                    winner=runs['first'],no_crystalline_olivine_mix=mix['chi2']))
    return ret

def nonlinear_pair(lam,K,M,y,W):
    # Profile covering fraction analytically. Nonlinear parameters are mean depth tau
    # and mixture fraction of two normalized pre-response opacity curves.
    reports={}
    for key,(ext,_,_) in K.items():
        T=lognormal_templates(ext)
        T/=((T@M.T).mean(1))[:,None]
        loss,_,_=two((T@M.T)@W,y@W)
        ranking=np.argsort(loss[I,J])
        picks=list(ranking[:10])+[ranking[int(f*(len(ranking)-1))] for f in (.1,.3,.5,.75,.99)]
        starts=[(.04,.9),(.25,.5),(.7,.1),(2.,.8),(5.,.2)]
        if not (key.startswith('Z') or key.startswith(('SiC','Fo95','Fo100','MgO','AmOlivine','Corundum'))):
            picks=picks[:5]+picks[-2:]
        candidates=[]
        for k in picks:
            a,b=T[I[k]],T[J[k]]
            def model(v):
                raw=-np.expm1(-v[0]*(v[1]*a+(1.-v[1])*b))
                m=raw@M.T
                w=m@W
                floor=np.clip((w@(y@W))/(w@w),0.,1.e6)
                return floor,m*floor
            def resid(v):
                return (y-model(v)[1])@W
            for init in starts:
                fit=least_squares(resid,init,bounds=([.001,0.],[8.,1.]),ftol=1.e-9,xtol=1.e-9,gtol=1.e-8,max_nfev=120)
                candidates.append(dict(chi2=squared(fit.fun),tau=fit.x[0],fraction=fit.x[1],
                        radii_um=A_GRID[[I[k],J[k]]],cover=model(fit.x)[0]*1.e-6,success=fit.success))
        candidates.sort(key=lambda d:d['chi2'])
        reports[key]=dict(best=candidates[0],n=len(candidates),converged=sum(int(r['success']) for r in candidates),
                          radii_pairs=len(picks),starts=starts)
    return reports

def zones(T,g):
    ranges={'early':[2,3,35,36],'core':[4,5,37,38],'late':[6,39],'far_T1_only':[7,8]}
    flat=sum(ranges.values(),[])
    assert len(set(flat))==len(flat)
    def fit(d,cov,ids):
        y=d[ids].mean(0)
        W=sym_white(cov/len(ids))
        vals={}
        for k in T:
            res=pair(T[k],y,W)
            vals[k]={name:res[name] for name in ['single_chi2','single_radius_um','gray_plus_one_chi2','gray_plus_one_radius_um']}
        return dict(indices=ids,red_blue=y[RED].mean()/y[BLUE].mean(),spectrum_ppm=y,
            normalized_by_four_red=y/y[RED].mean(),models=vals)
    out={}
    for name,ids in ranges.items():
        item={'joint':fit(g['DA'],g['C1'],ids),'pair_cov':fit(g['DA'],g['CP']*2.,ids)}
        for j,s in enumerate(([i for i in ids if i<20],[i for i in ids if i>20]),1):
            item[f'T{j}']=fit(g['DA'],g['C1'],s) if s else None
        out[name]=item
    return out

def zone_rivals(T,g,z):
    # One common optical shape with variable opacity per phase, compared with phase-dependent thin sizes.
    keys=['Z738_6','Z738_8','SiC_6','SiC_8']
    out={}
    for k in keys:
        history=[]
        for j,raw in enumerate(T[k]):
            x=raw/raw.mean()
            vals=[]
            for item in z.values():
                d=item['joint'];y=d['spectrum_ppm']
                W=sym_white(g['C1']/len(d['indices']))
                m=-np.expm1(-np.geomspace(.001,20.,101)[:,None]*x)
                a,_,_=two(np.vstack([m,np.ones(NCH)])@W,y@W)
                i=a[:-1,-1].argmin()
                vals.append(dict(chi2=a[i,-1],tau=np.geomspace(.001,20.,101)[i]))
            history.append(dict(radius_um=A_GRID[j],zones=vals,total=sum(x['chi2'] for x in vals)))
        out[k]=dict(best_common_opacity=min(history,key=lambda v:v['total']),
            thin_variable_sizes_total=sum(item['joint']['models'][k]['gray_plus_one_chi2'] for item in z.values()))
    return out

def check_spheres():
    x=np.array([2.]); m=np.array([1.5+.1j])
    qe,qs,ag=mie_solid(x,m,True)
    assert abs(qe[0]-1.94147843)<1.e-7 and abs(qs[0]-1.28616797)<1.e-7
    assert abs(ag[0]/qs[0]-.657083)<.00001
    vals={}
    y=np.geomspace(.02,100.,100)
    for f in [0.,.6,.8]:
        mi=np.full(len(y),1.5+0j)
        z=coated(y*f**(1/3),y,mi,True) if f else mie_solid(y,mi,True)
        vals[str(f)]=np.max(abs(z[0]-z[1]))
    assert max(vals.values())<1.e-8
    return dict(solid_qext=qe[0],solid_qsca=qs[0],solid_g=ag[0]/qs[0],lossless_delta=vals)

def run(g,lam,K):
    row=np.zeros(416)
    ix=g['good']
    row[ix]=np.maximum(0.,np.median(g['e18']['A'][OOT][:,ix],0))
    M=response_matrix(lam,g['wave_row'],row)
    assert np.max(abs(M.sum(1)-1.))<1.e-12
    T=project(K,lam,M)
    J=g['J'];W=g['Wsym']
    out={'spheres':check_spheres(),'radius_grid_um':A_GRID,'n_pairs':len(I),
         'library':{k:spec[2] for k,spec in species_library().items()},
         'R_at_5_7p5_10':[40,100,160],'wavelength_range_um':[lam.min(),lam.max()],
         'model_step_um':lam[1]-lam[0],'detector_weights':row,
         'T1':losses(T,g['T1'],g['CT']),'T2':losses(T,g['T2'],g['CT']),
         'full':losses(T,J,g['CJ'],True),'pair':losses(T,J,g['CPJ']),
         'diagonal':losses(T,J,np.diag(g['eJ']**2)),
         'prediction':cv(T,g),'mixtures':{},'method_losses':{},'stress':{},
         'shifts':global_shift(K,lam,M,J,g['CJ'])}
    for key,sel,cov in [('pure',g['pure'],g['CJ']),('pure_pair',g['pure'],g['CPJ']),
                         ('no_broad_red',np.arange(27),g['CJ']),('pure_7plus',np.arange(8,NCH),g['CJ'])]:
        u={k:a[:,sel] for k,a in T.items()}
        C=cov[np.ix_(sel,sel)]
        out[key]=losses(u,J[sel],C)
        out[key]['no_crystalline_olivine_mix']=mixture(u,J[sel],sym_white(C),populations(u)['no_crystalline_olivine'])
    for name,keys in populations(T).items():
        out['mixtures'][name]=mixture(T,J,W,keys)
        if name in ('Z_only','no_crystalline_olivine'):
            out['mixtures'][name+'_two']=mixture(T,J,W,keys,True)
    out['mixtures']['pair_no_crystalline_olivine']=mixture(T,J,sym_white(g['CPJ']),populations(T)['no_crystalline_olivine'])
    for m in g['method_rows']:
        k=m['key'];d=g['D'][k]
        cov,_=lw_cov(d[OOT],g['DD'][k])
        y=d[TR].mean(0)
        res=losses(T,y,cov/4.)
        out['method_losses'][k]=dict(winner=res['first'],chi2={l:v['chi2'] for l,v in res['models'].items()},
            no_crystalline_olivine_mix=mixture(T,y,sym_white(cov/4.),populations(T)['no_crystalline_olivine'])['chi2'])
    def stress(key,t):
        res=losses(t,J,g['CJ'])
        out['stress'][key]=dict(best=res['first'],chi2={k:v['chi2'] for k,v in res['models'].items()},
                       no_crystalline_olivine_mix=mixture(t,J,W,populations(t)['no_crystalline_olivine'])['chi2'])
    for scale in (.7,1.3):
        stress('R_x_'+str(scale),project(K,lam,response_matrix(lam,g['wave_row'],row,scale)))
    for temp in (None,600,1000,1500,2000):
        for disk in (False,True):
            if temp is None and not disk:continue
            stress(('finite_disk_' if disk else 'extinction_')+str(temp),project(K,lam,M,temperature=temp,finite_disk=disk))
    out['opacity']=nonlinear_pair(lam,K,M,J,W)
    out['zones']=zones(T,g)
    out['zone_rivals']=zone_rivals(T,g,out['zones'])
    return out

def convergence(g,lam,K,d):
    """Quadrature and splice checks for representative same-grid competitors."""
    M=response_matrix(lam,g['wave_row'],d['detector_weights'])
    lib=species_library()
    runs={}
    for nf in (8,16):
        by={}
        for key in ('Z551_8','Z738_6','SiC_6','SiC_8','Fo95_8'):
            name,shape=key.split('_')
            fs,anc,*_=lib[name]
            opt=[m_on_grid(f,lam,None if not anc else anc[i]) for i,f in enumerate(fs)]
            Ke=np.mean([dhs(m,lam,float(shape)/10,-nf)[0] for m in opt],axis=0)
            by[key]=pair(lognormal_templates(Ke@M.T),g['J'],g['Wsym'])
        runs[f'Gauss_Legendre_{nf}']=by
    short={}
    for key in ('Z551_8','Z738_6','Z300_8'):
        name,shape=key.split('_')
        fs,anc,*_=lib[name]
        opt=[m_on_grid(f,lam,a) for f,a in zip(fs,anc[::-1])]
        v=np.mean([dhs(m,lam,float(shape)/10)[0] for m in opt],axis=0)
        short[key]=pair(lognormal_templates(v@M.T),g['J'],g['Wsym'])
    runs['same_label_instead_of_reversed_axes']=short
    return runs

