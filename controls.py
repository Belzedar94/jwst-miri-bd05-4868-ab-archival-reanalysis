"""Training-only spatial projections, time trends, covariance, and injection tests."""
from collections import Counter
import itertools, hashlib
import numpy as np
from photometry import (OOT, TR, EDGES, NCH, BLUE, RED, I11, I9, detrend, contrast, channel_lc,
                        lw_cov, sym_white, lognormal_templates, A_GRID, bounded)
from timing import Profile, summary

def empirical(sub,train):
    """Refit both traces using only train, with batched, damped Gauss-Newton row fits.
    Evaluate the held frames only after fixing the templates and projection.
    The DO_NOT_USE and finiteness mask is static in the primary rows of these data.
    """
    assert len(np.unique(train))==len(train)
    x=np.arange(18,69,dtype=float)
    a=sub[:,97:396,18:69]
    ok=np.isfinite(a[train[0]])
    assert (np.isfinite(a)==ok[None]).all()
    med=np.median(a[train],axis=0)
    y=med[43:291]
    val=np.isfinite(y)
    level=np.ma.median(np.ma.masked_invalid(y[:,(x<=24)|(x>=58)]),axis=1).data
    params=np.stack([np.nanmax(y[:,15:22],axis=1)-level,level*0+35.8,
                     np.nanmax(y[:,26:32],axis=1)-level,level*0+46.5,level*0+1.4,level],axis=1)
    def model(theta):
        aa,ca,bb,cb,s,c=theta.T[:,:,None]
        u=(x-ca)/s; v=(x-cb)/s
        e=np.exp(-.5*u*u); q=np.exp(-.5*v*v)
        resid=np.where(val,y-(aa*e+bb*q+c),0.)
        j=np.stack((e,aa*u*e/s,q,bb*v*q/s,(aa*e*u*u+bb*q*v*v)/s,np.ones_like(u)),axis=-1)*val[:,:,None]
        return resid,j
    damp=np.full(len(y),1.e-3)
    residual,J=model(params)
    for it in range(24):
        JT=J.transpose(0,2,1)
        H=JT@J
        H+=np.eye(6)[None]*np.diagonal(H,axis1=1,axis2=2)[:,:,None]*damp[:,None,None]
        step=np.linalg.solve(H,JT@residual[:,:,None])[:,:,0]
        trial=np.clip(params+step,[0.,34.,0.,44.5,.7,-1e4],[1e7,37.5,1e7,48.5,5.,1e5])
        rr,jj=model(trial)
        use=(rr**2).sum(1)<(residual**2).sum(1)
        params[use]=trial[use];residual[use]=rr[use];J[use]=jj[use]
        damp=np.clip(damp*np.where(use,.3,5.),1e-12,1.e6)
    coeff=np.polyfit(np.arange(140,388),params[:,[1,3]],1)
    centers=np.c_[np.arange(97,396),np.ones(len(med))]@coeff
    # Fit the linear sky on the fixed outer strips of the held-out projection.
    sk=(x<24)|(x>=59)
    design=np.c_[np.ones(len(x)),x-40.]
    xm=design[None]*ok[:,:,None]*sk[None,:,None]
    sky=np.linalg.pinv(xm)@np.nan_to_num(med)[:,:,None]
    light=med-sky[:,:,0]@design.T
    grid=np.arange(181)*.1
    shapes=np.zeros((len(med),len(grid)))
    for i,c in enumerate(centers[:,0]):
        keep=ok[i]&(x>=20)&(x<=np.floor(c)+1)
        assert keep.sum()>=8 and (sk&ok[i]).sum()>=8
        dist=np.abs(x[keep]-c)
        order=dist.argsort()
        f=light[i,keep][order]
        profile=np.interp(grid,dist[order],np.maximum(0.,f),left=f[0],right=0.)
        shapes[i]=profile/profile.sum()
    sm=np.median(np.lib.stride_tricks.sliding_window_view(shapes,7,axis=0),axis=-1)
    dev=np.abs(x[None,None]-centers[3:-3,:,None])/.1
    lo=np.minimum(dev.astype(int),179)
    frac=dev-lo
    i=np.arange(len(sm))[:,None,None]
    kernels=np.where(dev<=180,sm[i,lo]*(1-frac)+sm[i,lo+1]*frac,0.)
    kernels/=kernels.sum(2,keepdims=True)
    X=np.concatenate([kernels.transpose(0,2,1),np.tile(design,(len(sm),1,1))],axis=2)*ok[3:-3,:,None]
    project=np.linalg.pinv(X)
    out=np.full((40,416),np.nan)
    out[:,100:393]=np.einsum('rk,srk->sr',project[:,0,:],np.nan_to_num(a[:,3:-3]))
    return out,coeff,project,kernels

def held(g,ids,extra=False):
    tr=np.setdiff1d(OOT,ids)
    assert not np.intersect1d(ids,np.r_[0,tr]).size
    pix,coef,project,kernels=empirical(g['sub'],tr)
    F=channel_lc(pix,g['wave_row'],extra=extra)
    D,sig,df=detrend(F,g['hr'],oot=tr)
    cov,sh=lw_cov(D[tr],df)
    counts=np.zeros(pix.shape[1])
    ok=np.isfinite(pix[tr]).all(0)
    counts[ok]=np.maximum(0.,np.median(pix[tr][:,ok],axis=0))
    return dict(train=tr,trace_coeffs=coef,project=project,kernels=kernels,flux=F,D=D,counts=counts,
                cov=cov/len(ids),shrinkage=sh,ids=np.asarray(ids),y=D[ids].mean(0))

def eclipse(g):
    ev=np.arange(20,23)
    h=held(g,ev,extra=True)
    tr=h['train'];F=h['flux']
    col=np.r_[0:27,29] # exclusive 11.75-12.00, never the overlapping long red bin
    fv=F[:,col]
    def bands(D):
        return np.stack((D[...,:12].mean(-1),D[...,12:].mean(-1)),axis=-1)
    ans=dict(holdout=ev,training=tr,band_edges_um=[[5.,8.],[8.,12.]],indices=col,models={})
    for mode in ('exp','lin','quad'):
        D,_,_=detrend(fv,g['hr'],mode,oot=tr)
        v=bands(D)
        ans['models'][mode]=dict(signed_ppm=v[ev].mean(0)-v[tr].mean(0),
                        comparison_mean_ppm=v[tr].mean(0),event_mean_ppm=v[ev].mean(0),
                        independent_scatter_proxy_ppm=v[tr].std(0,ddof=1)*np.sqrt(1/len(tr)+1/len(ev)))
    # Noise pool excludes eclipse and signal. Every draw repeats the trend estimation.
    rng=np.random.default_rng(873920)
    n=fv/np.median(fv[tr],0)
    anchor=np.r_[0,tr]
    b=bounded(n,g['hr'],anchor)
    profile=Profile(g['hr'],anchor)
    noise=n[tr]/b[tr]-1.
    noise=(noise-noise.mean(0))*np.sqrt(len(tr)/(len(tr)-4))
    ans['block_null']={}
    for L in (2,3,4):
        starts=np.array([i for i in range(len(tr)-L+1) if tr[i+L-1]-tr[i]==L-1])
        draws=[]
        for _ in range(32):
            j=rng.choice(starts,(32,(40+L-1)//L))
            ids=(j[:,:,None]+np.arange(L)).reshape(32,-1)[:,:40]
            f=b[None]*(1+noise[ids])
            f/=np.median(f[:,tr],axis=1)[:,None]
            mod=profile.fit(f.transpose(1,0,2).reshape(40,-1))[0].reshape(40,32,-1).transpose(1,0,2)
            v=bands(1e6*(1.-f/mod))
            draws.append(v[:,ev].mean(1)-v[:,tr].mean(1))
        draws=np.vstack(draws)
        ans['block_null'][str(L)]={**summary(draws),'draws':len(draws),'permitted_starts':tr[starts]}
    return ans

def evaluate(T):
    """One lognormal + gray, empirical held-out covariance. Scores all candidates with identical masks."""
    order=['Z738_6','SiC_6','Enstatite_6','AmOlivine_6','Quartz_6','Corundum_6']
    mats=np.vstack([T[k] for k in order])
    def make(cov):
        W=sym_white(cov)
        A=mats@W;b=np.ones(NCH)@W
        v=A@b; dd=b@b; aa=(A*A).sum(1)
        det=aa*dd-v**2
        def score(y):
            # One score or a batch, first column is a nonnegative gray only.
            yt=np.atleast_2d(y)@W
            yy=(yt*yt).sum(1)
            c=yt@A.T; d=yt@b
            gray=yy-np.maximum(0,d)**2/dd
            amp=(dd*c-d[:,None]*v)/det
            floor=(aa*d[:,None]-v*c)/det
            single=yy[:,None]-np.maximum(c,0)**2/aa
            both=yy[:,None]-amp*c-floor*d[:,None]
            losses=np.minimum(single,gray[:,None])
            losses=np.where((amp>=0)&(floor>=0),np.minimum(losses,both),losses)
            loss=losses.reshape(len(yt),len(order),-1)
            best=loss.min(2)
            out=[]
            for j in range(len(yt)):
                i=best[j].argmin()
                z=gray[j]-best[j,i]
                out.append(dict(winner=order[i] if z>10 else 'gray',C_ppm=contrast(np.atleast_2d(y)[j]),
                            gray_chi2=gray[j],best_chi2=best[j,i],delta_gray=z,
                            delta_rival=best[j,1:].min()-best[j,0],Z_gain=gray[j]-best[j,0]))
            return out
        return score
    return make,order

def run(g,lam,library):
    from scattering import response_matrix
    fine={k:lognormal_templates(v[0],.4,range(0,len(A_GRID),2)) for k,v in library.items()}
    def setup(h):
        M=response_matrix(lam,g['wave_row'],h['counts'])
        return {k:v@M.T for k,v in fine.items()}
    target=held(g,TR)
    factory,order=evaluate(setup(target))
    ans=dict(evaluator={'library':order,'width_ln':.4,'radii_um':A_GRID[::2],'min_improvement_exclusive':10.,
             'gray_floor':'nonnegative','decision':'minimum loss across all one-lognormal plus gray fits, else gray'})
    ans['target']=ref=factory(target['cov'])(target['y'])[0]
    ans['target']['r']=np.corrcoef(target['D'][TR[:2]].mean(0),target['D'][TR[2:]].mean(0))[0,1]
    ans['target']['trace_coeffs']=target['trace_coeffs']
    ans['target']['max_abs_C_difference_from_main_ppm']=abs(contrast(target['y'])-g['C_main'])
    assert ans['target']['max_abs_C_difference_from_main_ppm']<10.
    for name in ('B','skyL','skyR'):
        d=g['D'][name]
        cov,_=lw_cov(d[OOT])
        ans[name]=factory(cov/len(TR))(d[TR].mean(0))[0]
    # Perturb withheld pixels and demonstrate that training projections remain numerically identical.
    changed=g['sub'].copy()
    check=np.arange(10,14)
    changed[check,110:389,32:40]*=.98
    h0,h1=held(g,check),held({**g,'sub':changed},check)
    for k in ('project','trace_coeffs','cov','counts'):
        assert np.array_equal(h0[k],h1[k])
    assert np.array_equal(h0['D'][h0['train']],h1['D'][h1['train']])
    ans['leakage_test']=dict(mask=check,train=h0['train'],max_cov_change=np.abs(h0['cov']-h1['cov']).max(),
        max_projection_change=np.abs(h0['project']-h1['project']).max(),held_change_ppm=np.mean(h1['y']-h0['y']))
    assert abs(ans['leakage_test']['held_change_ppm'])>1e4
    disjoint=[np.arange(i,i+4) for i in range(10,30,4)]
    pairs=[np.array([a,a+1,b,b+1]) for a,b in itertools.combinations(range(10,32),2) if b-a>=3]
    assert len(pairs)==190 and len(np.unique(np.concatenate(disjoint)))==4*len(disjoint)
    conf={k:Counter() for k in ['gray',*order,'Fo95_6','Fo100_6','Z300_8','Z551_8','MgO_6']}
    for label,windows in [('disjoint',disjoint),('overlapping',pairs)]:
        rows=[]
        for j,ids in enumerate(windows):
            h=held(g,ids)
            T=setup(h)
            ev=evaluate(T)[0](h['cov'])
            stat=ev(h['y'])[0]
            rows.append(dict(held=ids,train=h['train'],trace_coeffs=h['trace_coeffs'],
                shrinkage=h['shrinkage'],**stat))
            if label=='overlapping':
                # Inject after extraction into actual four-frame held-out photometry. No injected data in training.
                sims=[]
                for name in conf:
                    shape=np.ones(NCH) if name=='gray' else T[name][j%9]
                    amplitude=3500*(.4+.6*shape/shape.mean())
                    sims.append((1.e6*(1-(1-h['D'][ids]/1.e6)*(1-amplitude/1.e6))).mean(0))
                for name,v in zip(conf,ev(np.stack(sims))):
                    conf[name][v['winner']]+=1
        ans[label]=dict(rows=rows,n=len(rows),winners=dict(Counter(row['winner'] for row in rows)),
            at_or_above={k:sum(bool(row[k]>=ref[k]) for row in rows) for k in ('C_ppm','delta_gray','Z_gain','delta_rival')},
            maxima={k:max(row[k] for row in rows) for k in ('C_ppm','delta_gray','Z_gain','delta_rival')})
        print(label,len(rows),ans[label]['winners'],flush=True)
    ans['injections']={'mean_ppm':3500,'gray_fraction':.4,'tested_radii_um':A_GRID[::2][:9],
                       'confusion':{k:dict(v) for k,v in conf.items()}}
    return ans
