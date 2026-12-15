"""Conditional counterexamples and stress tests. These models do not identify a force or a temperature."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import brentq,nnls
from photometry import (T_STAR,RAW,A_GRID,OOT,TR,P_ORB,RED,BLUE,EDGES,NCH,MIDS,
                    T0_CONJ_OBERG,sha256,contrast,two_band,sym_white,lw_cov,detrend)
from timing import timing
from scattering import (m_on_grid,mie_solid,species_library,response_matrix,dhs)
from mineral import losses,project,mixture,populations,lognormal_templates

def black(w,T):
    return w**-5/np.expm1(14387.76877/(w*T))

def grains():
    # Optical proxy also used for the heating and cooling check. Do not equate this with pure San Carlos.
    path=Path(RAW)/'oliv_vis.txt'
    assert sha256(path)==json.loads((Path(RAW)/'priority_evidence/stubachtal.json').read_bytes())['sha256']
    nu,n,k=np.loadtxt(path,skiprows=5).T
    vis=1.e4/nu[::-1];n=n[::-1];k=k[::-1]
    lam=np.geomspace(.20,50.,950)
    short=np.interp(lam,vis,n)+1j*np.interp(lam,vis,k)
    fps,anc,*_=species_library()['Z738']
    ir=np.mean([m_on_grid(f,lam,anchor=a) for f,a in zip(fps,anc)],axis=0)
    out={}
    for multiplier in [1.,10.,.1]:
        m=np.where(lam<2.,short.real+1j*short.imag*multiplier,ir)
        cases=[]
        for i in [5,8,10,12,15,17]:
            a=A_GRID[i]
            qext,qsca,gq=mie_solid(2*np.pi*a/lam,m,True)
            ab=qext-qsca
            assert np.min(ab)>-1.e-7
            def integrate(u):return np.trapezoid(u,x=lam)
            star=black(lam,T_STAR)
            qp=integrate(star*(qext-gq))/integrate(star)
            beta=.574*(.192/.70)*qp/(3.*a)
            thermal=brentq(lambda T:4*integrate(black(lam,T)*ab)-integrate(star*ab)/6.4**2,130.,3600.)
            cases.append(dict(index=i,a_um=a,stellar_Qpr=qp,beta=beta,proxy_equilibrium_K=thermal))
        out[str(multiplier)]=cases
    return out

def orbits(cases,g,K,M):
    """Collisionless launch at unit radius, reduced stellar GM, edge-on straight rays, b=0.05.
    Ages are in orbital periods. Each RATE segment is integrated over its actual phase extent.
    The exponential loss of particle number is a survival proxy, not a mineral vapor-pressure law.
    """
    from timing import phase
    ages=np.linspace(0.,5.,3601)
    theta=2*np.pi*ages
    phases=np.array([np.linspace(*phase(g['bjd'][[i,j-1]],T0_CONJ_OBERG),23) for i,j in g['cuts']])
    assert np.all(np.diff(phases[np.r_[1:10,33:40]],axis=1)>0.)
    # Only use actual transit windows. Diagnostic loss assumes independent segments with a common two-band covariance.
    ids=[np.arange(1,10),np.arange(33,40)]
    phases=phases[np.concatenate(ids)]
    m0=K['Z738_6'][0]@M.T
    z=two_band(g['DA'])
    W=sym_white(lw_cov(z[OOT])[0])
    result={}
    for name,use_beta,speeds,radius_dependent in [('radiation',True,[0.],False),
                ('radiation_launch',True,[-.02,-.01,0.,.01,.02],False),
                ('radiation_launch_loss',True,[-.02,-.01,0.,.01,.02],True),
                ('launch_only',False,[-.02,-.01,0.,.01,.02],False),
                ('launch_loss_only',False,[-.02,-.01,0.,.01,.02],True)]:
        rows=[]
        for u in speeds:
            cache=[]
            for q in cases:
                gm=1.-(q['beta'] if use_beta else 0.)
                ecc=(1.+u)**2/gm-1.
                assert abs(ecc)<1.
                sem=1./(1.-ecc)
                mean=theta*np.sqrt(gm/sem**3)
                E=mean.copy()
                for _ in range(10):
                    E-=(E-ecc*np.sin(E)-mean)/(1.-ecc*np.cos(E))
                assert np.max(abs(E-ecc*np.sin(E)-mean))<1.e-10
                pos=sem*(np.cos(E)-ecc+1j*np.sqrt(1.-ecc**2)*np.sin(E))*np.exp(-1j*theta)
                r=np.abs(pos)
                center=-np.angle(pos)/(2.*np.pi)
                half=np.arcsin(np.sqrt((1./(6.4*r)**2-(.05/6.4)**2)/(1.-(.05/6.4)**2)))/(2*np.pi)
                band=two_band(m0[[q['index']]])[0]
                cache.append((center,half,band,q['a_um']))
            for shift in (-60.,-30.,0.,30.,60.):
                shape=[]
                for center,half,band,a in cache:
                    phi=phases-shift/(P_ORB*1440.)
                    # Sum exact angular overlap for this box-integrated segment, allowing phase wrap.
                    diff=(phi.mean(1)[:,None]-center[None]+.5)%1.-.5
                    width=np.ptp(phi,axis=1)[:,None]
                    overlap=np.maximum(0.,np.minimum(diff+width/2.,half)-np.maximum(diff-width/2.,-half))/width
                    shape.append((overlap,band,a))
                for life in (.2,.6,1.5,3.):
                    X=[]
                    for overlap,band,a in shape:
                        survival=np.exp(-ages/(life*(a if radius_dependent else 1.)))
                        profile=(overlap@survival)/survival.sum()
                        X.append(profile[:,None]*band[None])
                    train=np.stack(X).transpose(1,0,2)@W
                    train=train.transpose(1,0,2).reshape(len(X),-1)
                    x,y=np.split(train,[2*len(ids[0])],axis=1)
                    a=(z[ids[0]]@W).ravel(); b=(z[ids[1]]@W).ravel()
                    def fit(A,a,B,b):
                        w,n=nnls(A.T,a)
                        med=w@B
                        gain=max(0.,med@b/max(med@med,1.e-24))
                        return dict(train_chi2=n*n,test_scaled_chi2=np.sum((med*gain-b)**2),weights=w,scale=gain)
                    rows.append(dict(u=u,life=life,conjunction_offset_min=shift,T1=fit(x,a,y,b),T2=fit(y,b,x,a)))
        result[name]=dict(grid_count=len(rows),T1_train_best=min(rows,key=lambda h:h['T1']['train_chi2']),
                         T2_train_best=min(rows,key=lambda h:h['T2']['train_chi2']))
    return result

def perturb(g):
    out={}
    for temp in (600,1000,1500,2000):
        ratio=black(MIDS,temp)/black(MIDS,T_STAR)
        ratio/=ratio[25]
        sign=[]
        for delta in (-200.,200.):
            d=g['DA'].copy()
            for j in [np.arange(1,10),np.arange(33,40)]:
                d[j]+=delta*np.linspace(-1.,1.,len(j))[:,None]*ratio
            z=two_band(d)
            sign.append(dict(delta=delta,C_ppm=contrast(d[TR].mean(0)),lags=timing(z,g['hr'],g['ph'],np.arange(40),g['bjd'],g['cuts'])))
        out[str(temp)]=sign
    tls=[]
    for T in (2800,3500,4000,5000):
        for f in (.1,.3,.5):
            factor=1.-f+f*black(MIDS,T)/black(MIDS,T_STAR)
            y=g['J']*factor
            tls.append(dict(T=T,f=f,corrected_C_ppm=contrast(y),gray_3500_apparent_C_ppm=contrast(3500./factor)))
    nuisance={}
    for label,v in [('B',g['D']['B']),('left',g['D']['skyL']),('right',g['D']['skyR']),
                    ('centroid',np.tile(g['cent'][:,None],(1,NCH)))]:
        d=g['DA'].copy()
        for j in range(NCH):
            x=v[:,j]-v[OOT,j].mean()
            d[:,j]-=x*((x[OOT]@d[OOT,j])/(x[OOT]@x[OOT]))
        nuisance[label]=dict(C_ppm=contrast(d[TR].mean(0)),
                    lags=timing(two_band(d),g['hr'],g['ph'],np.arange(40),g['bjd'],g['cuts']))
    for f in (-.2,.2):
        d=detrend(g['lcs']['A']+f*g['lcs']['B'],g['hr'])[0]
        nuisance[f'leak{f}']=dict(C_ppm=contrast(d[TR].mean(0)),lags=timing(two_band(d),g['hr'],g['ph'],np.arange(40),g['bjd'],g['cuts']))
    split={str(k):[[np.mean(g['DA'][id_][:,s],axis=0).mean()-g['DA'][id_,16].mean() for s in slices] for id_ in (TR[:2],TR[2:])] for k,slices in [('C',[[24],[25]]),('red_half',[[23,24],[25,26]])]}
    return dict(thermal_tilt=out,unocculted_blackbody_patches=tls,OOT_nuisance=nuisance,split_against_9p125=split)

def run(g,lam,K,d):
    M=response_matrix(lam,g['wave_row'],d['detector_weights'])
    grain=grains()
    return dict(scenarios=grain,dynamics=orbits(grain['1.0'],g,K,M),systematics=perturb(g))
