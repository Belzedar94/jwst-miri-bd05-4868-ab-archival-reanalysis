"""Same phase cuts for both products. Positive values mean later red absorption."""
from photometry import (np, P_ORB, T0_MINLIGHT, T0_CONJ_OBERG, OOT, TAUS, TR, 
                        WIN_T1, WIN_T2, WIN_T1X, WIN_T1F, BLUE, RED, NCH, detrend,
                        bounded, contrast, two_band)
WINDOWS = {'wide':(-.0989,.0448), 'narrow':(-.084,.0298)}
NATIVE = {'native_T1':WIN_T1,'native_T2':WIN_T2,'extended_T1':WIN_T1X,'long_T1':WIN_T1F}
def phase(t, t0=T0_MINLIGHT):
    return ((t-t0)/P_ORB+.5)%1-.5

def weights(hr,ph,seg,bjd,cuts):
    """Build zeroth and first moments. Native/center weights, exact exposure overlap and linear interpolation."""
    scale=P_ORB*1440.
    wc={}
    def point(label,m):
        assert np.any(m)
        wc[label]=(m.astype(float), ph*scale*m)
    for k,j in NATIVE.items():
        point(k,np.isin(seg,j))
    # Segments/subbins cover intervals between consecutive integration centers plus a half-cadence on each side.
    dt=.5*np.median(np.diff(bjd))
    a,b=np.array(cuts).T
    left,right=phase(bjd[a]-dt),phase(bjd[b-1]+dt)
    # Adjacent edges within each contiguous exposure use the same midpoint. Gaps are not filled.
    joined=np.flatnonzero(bjd[a[1:]]-bjd[b[:-1]-1]<3*dt)
    left[joined+1]=right[joined]=phase((bjd[a[joined+1]]+bjd[b[joined]-1])*.5)
    for tag,(lo,hi) in WINDOWS.items():
        for j,which in enumerate((hr<15,hr>15),1):
            m=(ph>lo)&(ph<hi)&which
            point(f'{tag}_centers_T{j}',m)
            a1=np.maximum(left,lo); b1=np.minimum(right,hi)
            w=np.maximum(b1-a1,0)*which
            assert np.isclose(w.sum(),hi-lo,atol=1e-8), (tag,w.sum())
            wc[f'{tag}_overlap_T{j}']=(w,w*(a1+b1)*0.5*scale)
    # Common interpolation only on overlapping center support. No extrapolation at truncated T2.
    for tag,windows in [('linear_common',(WIN_T1, WIN_T2)),('linear_broad',(WIN_T1F,np.arange(34,40)))]:
        ids=[np.flatnonzero(np.isin(seg,s)) for s in windows]
        lo=max(ph[i[0]] for i in ids);hi=min(ph[i[-1]] for i in ids)
        g=np.linspace(lo,hi,401)
        for j,idx in enumerate(ids,1):
            y=np.zeros((len(g),len(hr)))
            bidx=np.clip(np.searchsorted(ph[idx],g),1,len(idx)-1)
            l,r=idx[bidx-1],idx[bidx]
            v=(g-ph[l])/(ph[r]-ph[l])
            y[np.arange(len(g)),l]=1-v
            y[np.arange(len(g)),r]=v
            wc[f'{tag}_T{j}']=(np.trapezoid(y,x=g,axis=0),np.trapezoid(y*g[:,None]*scale,x=g,axis=0))
    return wc

def moments(z,w):
    # z has shape (simulations, times, bands)
    den,num=np.stack(list(w.values())).transpose(1,0,2)
    d=np.matmul(den,z)
    t=np.matmul(num,z)/d
    return (t[:,:,1]-t[:,:,0]),t,d

def timing(z,hr,ph,seg,bjd,cuts):
    return dict(zip((w:=weights(hr,ph,seg,bjd,cuts)),moments(z[None],w)[0][0]))

def support(w,ph,seg,hr,z):
    y,t,d=moments(z[None],w)
    out={}
    for i,(tag,(zeroth,first)) in enumerate(w.items()):
        idx=np.flatnonzero(zeroth>0)
        out[tag]=dict(n=len(idx),segments=np.unique(seg[idx]),first_last_centers=ph[idx[[0,-1]]],
            centroid_blue_red_min=t[0,i],signed_mean_ppm=d[0,i]/zeroth.sum(),
            lag_min=y[0,i],clipped_sensitivity_min=moments(z.clip(0)[None],{tag:(zeroth,first)})[0][0,0])
    for key,ids in [('linear_common',(WIN_T1,WIN_T2)),('linear_broad',(WIN_T1F,np.arange(34,40)))]:
        ends=[ph[np.isin(seg,s)][[0,-1]] for s in ids]
        for j in (1,2):out[f'{key}_T{j}']['phase_bounds']=[max(e[0] for e in ends),min(e[1] for e in ends)]
    return out

class Profile:
    """Residualize exp on constant and line, then profile by exact linear least squares per grid value."""
    def __init__(self,hr,anchor):
        self.j=anchor
        self.x=np.column_stack([np.ones(len(hr)),hr-20.])
        self.e=np.exp(-hr[:,None]/TAUS)
        self.p=np.linalg.pinv(self.x[anchor])
        self.s=self.p@self.e[anchor]
        self.u=self.e[anchor]-self.x[anchor]@self.s
        self.den=(self.u*self.u).sum(0)[:,None]

    def fit(self,F):
        f=F[self.j]
        line=self.p@f
        amp=(self.u.T@(f-self.x[self.j]@line))/self.den
        gain=amp**2*self.den
        valid=(np.abs(amp)<=.1)&(np.abs(line[1]-self.s[1,:,None]*amp)<=.01)&(np.abs(line[0]-self.s[0,:,None]*amp-1)<=.1)
        assert np.all(valid.any(0))
        k=np.where(valid,gain,-np.inf).argmax(0)
        c=amp[k,np.arange(len(k))]
        return self.x@(line-self.s[:,k]*c)+self.e[:,k]*c,k

def summary(q):
    p=np.percentile(q,[2.5,50.,97.5],axis=0)
    return dict(sd=np.std(q,axis=0,ddof=1),q025=p[0],median=p[1],q975=p[2])

def bootstrap(f,hr,seg,w,oot,anchor,blocks,seed):
    """Circular blocks preserve all channels. Both signal and null use the same synthetic noise and refitted trend."""
    profile=Profile(hr,anchor)
    n=f/np.median(f[oot],0)
    ref=bounded(n,hr,anchor)
    bgrid,grid=profile.fit(n)
    out=dict(taus_hours=TAUS,baseline_tau_indices=grid,
        grid_lags_min=dict(zip(w,moments(two_band(1e6*(1.-n/bgrid))[None],w)[0][0])),
        grid_C_ppm=contrast((1e6*(1.-n/bgrid))[np.isin(seg,TR)].mean(0)))
    signal=1.-n/ref
    keep=np.isin(seg,np.r_[1:10,33:40])
    signal[~keep]=0.
    core=np.isin(seg,TR)
    shape=signal[core].mean(0)
    common=signal[:,BLUE].mean(1)[:,None]*shape[None]/shape[BLUE].mean()
    assert np.abs(moments(two_band(common)[None],w)[0]).max()<1.e-8
    noise=n[oot]/ref[oot]-1.
    noise=(noise-noise.mean(0))*np.sqrt(len(oot)/(len(oot)-4))
    rng=np.random.default_rng(seed)
    observed=1e6*signal
    y0=moments(two_band(observed)[None],w)[0][0]
    for L,N in blocks:
        results=[]; pseudo=[]; colors=[]
        for start in range(0,N,32):
            q=min(32,N-start)
            idx=rng.integers(len(noise),size=(q,(len(seg)+L-1)//L))
            idx=((idx[:,:,None]+np.arange(L))%len(noise)).reshape(q,-1)[:,:len(seg)]
            noisy=ref[None]*(1.+noise[idx])
            norm=np.median(noisy[:,oot],axis=1)[:,None]
            noisy=noisy/norm
            model=profile.fit(noisy.transpose(1,0,2).reshape(len(seg),-1))[0].reshape(len(seg),q,-1).transpose(1,0,2)
            # Anchor and OOT are disjoint from signal rows, so this is also the trend of the injected light curves.
            assert not keep[anchor].any()
            ratio=noisy/model
            for scale,store in ((signal,results),(common,pseudo)):
                dep=1.e6*(1.-ratio*(1.-scale[None]))
                if scale is signal:
                    colors.append(contrast(dep[:,core].mean(1)))
                z=np.stack([dep[:,:,BLUE].mean(2),dep[:,:,RED].mean(2)],axis=2)
                store.append(moments(z,w)[0])
        real,null=np.vstack(results),np.vstack(pseudo)
        assert np.isfinite(real).all() and np.isfinite(null).all()
        out[f'L{L}']=dict(block_bins=L,block_minutes=L*np.median(np.diff(hr))*60,draws=N,
            C_ppm=summary(np.concatenate(colors)),lag_min={k:summary(real[:,i]) for i,k in enumerate(w)},
            achromatic_min={k:{**summary(null[:,i]),'ge_observed':np.count_nonzero(null[:,i]>=y0[i])}for i,k in enumerate(w)})
    return out

def run(g):
    bjd,hr,ph,cuts=(g[k] for k in ('bjd','hr','ph','cuts'))
    xF=g['xF']
    seg=np.arange(40)
    wr=weights(hr,ph,seg,bjd,cuts)
    zr=two_band(g['DA'])
    out={'windows_phase':WINDOWS,'rate':support(wr,ph,seg,hr,zr),'rate_series':dict(h=hr,phase=ph,phase_conj=g['ph_conj'],z_ppm=zr),
         'primary_epoch_bjd_tdb':T0_MINLIGHT,'alternative_epoch_bjd_tdb':T0_CONJ_OBERG,
         'conjunction_earlier_minutes':(T0_MINLIGHT-T0_CONJ_OBERG)*1440.,'period_d':P_ORB}
    anchors=np.r_[0,OOT]
    out['rate_blocks']=bootstrap(g['lcs']['A'],hr,seg,wr,OOT,anchors,[(1,1000),(2,1000),(4,2000),(6,1000)],8739)
    fine={}
    for nsub in (10,20):
        groups=[i for a,b in cuts for i in np.array_split(np.arange(a,b),nsub)]
        hx=np.array([np.mean((bjd[i]-bjd[0])*24.) for i in groups])
        sx=np.repeat(seg,nsub)
        px=phase(bjd[0]+hx/24.)
        cx=[(int(i[0]),int(i[-1]+1)) for i in groups]
        fx=np.array([np.nanmedian(xF[i,:NCH],axis=0) for i in groups])
        assert np.isfinite(fx).all()
        mx=np.flatnonzero(np.isin(sx,OOT))
        wx=weights(hx,px,sx,bjd,cx)
        item={'median_minutes':np.median(np.diff(hx))*60,'n':len(hx)}
        for mode,trim in [('exp',.3),('exp',0.),('lin',0.),('quad',0.)]:
            if nsub==20 and trim==0:continue
            ax=np.r_[np.flatnonzero((sx==0)&(hx>=trim)),mx]
            D,_,_=detrend(fx,hx,mode,mx,ax)
            z=two_band(D)
            label='exp_trim' if trim else mode
            item[label]=dict(C_ppm=contrast(D[np.isin(sx,TR)].mean(0)), windows=support(wx,px,sx,hx,z))
            if nsub==10 and trim:
                item['series']=dict(h=hx,phase=px,seg=sx,z_ppm=z,C_ppm=contrast(D),integration_bounds_half_open=cx)
                item['blocks']=bootstrap(fx,hx,sx,wx,mx,ax,[(5,512),(10,1024),(20,1024),(40,1024)],87390)
        fine[str(nsub)]=item
    out['x1dints']=fine
    return out
