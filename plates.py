"""Three technical plates. Keys sit outside data rectangles. All values come from the reduction."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.collections import LineCollection
from pathlib import Path
import numpy as np
from photometry import MIDS,EDGES,NCH,BLUE,RED,TR,OOT,FIG,OUTPUTS,A_GRID,two_band
from timing import WINDOWS

BG='#06070A';INK='#ECEAE4';GOLD='#DEC296';BLUEINK='#7AB7E3';MUTED='#AFB3BB';RUL='#30343E'
plt.rcParams.update({'figure.facecolor':BG,'axes.facecolor':BG,'font.family':'DejaVu Sans','font.size':11,
    'text.color':INK,'axes.labelcolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'axes.edgecolor':RUL,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.unicode_minus':True,
    'xtick.major.size':4,'ytick.major.size':0,'axes.labelpad':6,'ytick.major.pad':7,
    'savefig.facecolor':BG,'legend.frameon':False,'legend.fontsize':10.2,'lines.linewidth':1.7})

def label(f,x,y,s,size=11,c=MUTED,**kw):
    return f.text(x,y,s,fontsize=size,color=c,va='center',**kw)
def rule(f,y):
    f.add_artist(Line2D([.052,.954],[y,y],color=RUL,transform=f.transFigure,lw=.85))
def page(num,headline,sub):
    f=plt.figure(figsize=(18,14),dpi=160)
    label(f,.052,.963,f'BD+05 4868 Ab     /     JWST   ·   MIRI LRS     /     GO 8739',11,GOLD,family='DejaVu Sans Mono')
    label(f,.954,.963,f'ARCHIVAL REANALYSIS     {num:02d} / {len(OUTPUTS)-1:02d}',11,MUTED,ha='right',family='DejaVu Sans Mono')
    label(f,.052,.921,headline,26,INK,family='DejaVu Serif')
    label(f,.052,.882,sub,12.6)
    rule(f,.855);rule(f,.062)
    label(f,.052,.033,'Observations by M. Hon, N. Tusay and the GO 8739 team    ·    9 to 11 October 2025 UTC',10.7)
    label(f,.954,.033,'MIRI   /   P750L   ·   slitless',10.7,ha='right')
    return f

def panel(f,x,y,title):
    label(f,x,y,title,14.,INK,weight='medium')

def axes(f,x,y,w,h,yl='',xl=''):
    ax=f.add_axes([x,y,w,h])
    ax.set_ylabel(yl);ax.set_xlabel(xl)
    ax.margins(x=.045,y=.12)
    return ax

def key(ax,n,y=1.03,**kw):
    return ax.legend(loc='lower left',bbox_to_anchor=(0,y),ncol=n,borderaxespad=0.,
                     columnspacing=1.25,handletextpad=.6,handlelength=2.1,**kw)
def zero(ax):
    ax.axhline(0,color=RUL,lw=1.,zorder=-5)
def ticks(ax):
    ax.set_xticks(np.arange(5,13))
def save(f,num):
    f.canvas.draw()
    renderer=f.canvas.get_renderer()
    check=[]
    for ax in f.axes:
        leg=ax.get_legend()
        if leg is not None:
            b=leg.get_window_extent(renderer)
            assert not b.overlaps(ax.bbox) and b.x1<f.bbox.x1-20
        def inside(xy):
            if len(xy)==0:return
            pts=ax.transData.transform(np.asarray(xy))
            assert np.isfinite(pts).all()
            assert np.all(pts>=ax.bbox.min-1.) and np.all(pts<=ax.bbox.max+1.),(num,ax.get_ylabel(),pts.min(0),pts.max(0))
        for a in ax.lines:
            if a.get_transform()==ax.transData:inside(a.get_xydata())
        for a in ax.collections:
            if isinstance(a,LineCollection) and a.get_transform()==ax.transData:
                for xy in a.get_segments():inside(xy)
        check.append(dict(n_lines=len(ax.lines),xlim=ax.get_xlim(),ylim=ax.get_ylim()))
    for t in f.findobj(Text):
        if not t.get_visible() or not t.get_text():continue
        assert not any(c in t.get_text() for c in ('\u2013','\u2014'))
        box=t.get_window_extent(renderer)
        assert np.all(box.min>=0.) and np.all(box.max<=f.bbox.max),t.get_text()
    f.savefig(Path(FIG)/Path(OUTPUTS[num]).name,dpi=f.dpi,metadata={'Software':'Matplotlib Agg'})
    plt.close(f)
    return check

def spectrum(g,d):
    best=d['full']['first'];models=d['full']['models']
    key_sic=min((k for k in models if k.startswith('SiC')),key=lambda k:models[k]['chi2'])
    top=models[best]; rival=models[key_sic]
    f=page(1,'Both transits show a trough near 9 µm and a peak near 11 µm',
           f"Core contrast   {g['C_T1']:,.0f} and {g['C_T2']:,.0f} ppm     /     Pearson r = {g['r_corr']:.5f} across {len(MIDS)} channels     /     A single scale leaves χ² = {g['chi_al']:.1f} for {len(MIDS)-1} nominal degrees of freedom.")
    panel(f,.053,.822,f"A    Two events in a {np.ptp(g['bjd'])*24:.2f}-hour visit")
    ax=axes(f,.108,.565,.35,.192,'Mean depth (ppm)','Hours since first integration, BJD TDB')
    zero(ax)
    for code,co,mark,st,txt in [('A',GOLD,'o','-','Host A'),('B',MUTED,'x','--','Companion B, same rows')]:
        ax.plot(g['hr'],g['D'][code].mean(1),st,marker=mark,color=co,label=txt,ms=4.5)
    key(ax,2);label(f,.052,.488,'Equal channel weights over 5.00 to 12.65 µm. B has a different wavelength scale.',9.8)
    panel(f,.525,.822,'B    Core spectra and the companion')
    ax=axes(f,.585,.565,.36,.192,'Depth (ppm)','Wavelength assigned to A (µm)')
    zero(ax);ticks(ax)
    for y,err,co,mark,line,k in [(g['T1'],g['eT'],GOLD,'o','-','T1'),(g['T2'],g['eT'],BLUEINK,'s','--','T2'),
                       (g['D']['B'][TR].mean(0),g['S']['B']/2,MUTED,'x',':','B at both cores')]:
        ax.errorbar(MIDS,y,yerr=err,color=co,ls=line,marker=mark,ms=4.,elinewidth=.9,capsize=2.,label=k)
    key(ax,3);label(f,.525,.488,'Bars show scatter from the reference segments scaled for the mean. No plotting offsets.',9.8)
    rule(f,.463)
    panel(f,.052,.432,'C    The best tested pairs still leave structure')
    ax=axes(f,.108,.166,.35,.192,'Mean core depth (ppm)','Wavelength (µm)')
    ticks(ax)
    ax.errorbar(MIDS,g['J'],yerr=g['eJ'],color=INK,fmt='o',ms=4.6,elinewidth=1.,capsize=2.,label='Joint depth',zorder=5)
    ax.plot(MIDS,top['model_ppm'],color=GOLD,lw=2.6,label=f"{best[1:4]} K, f = 0.{best[-1]}")
    ax.plot(MIDS,models['Z738_6']['model_ppm'],color=MUTED,ls=':',label='738 K, f = 0.6')
    ax.plot(MIDS,rival['model_ppm'],color=BLUEINK,ls='--',label=f'SiC, f = 0.{key_sic[-1]}')
    key(ax,4,fontsize=9.6)
    label(f,.052,.090,f"San Carlos χ² = {top['chi2']:.1f} for {d['full']['nominal_bimodal_dof']} nominal degrees of freedom. SiC χ² = {rival['chi2']:.1f}.  f = maximum void fraction.",9.7)
    panel(f,.525,.432,'D    Residuals of the preferred pair')
    for y,h,arr,yl,j in [(.29,.089,top['residual_ppm'],'Raw (ppm)',0),(.166,.089,top['sym_white_residual'],'Whitened',1)]:
        ax=axes(f,.585,y,.36,h,yl,'Wavelength (µm)' if j else '')
        ticks(ax);zero(ax)
        if not j:ax.tick_params(labelbottom=False)
        ax.plot(MIDS,arr,'o-',color=GOLD if not j else INK,ms=4.2,lw=1.2)
    label(f,.525,.090,'Observed minus model. Symmetric whitening mixes wavelengths and preserves total χ².',9.7)
    return save(f,1)

def timing_plate(g,d,t):
    short=t['x1dints']['10'];period=t['period_d']
    vals=[short['exp_trim']['windows']['wide_centers_T'+j]['lag_min'] for j in ('1','2')]
    f=page(2,'The center of red absorption comes later in both events',
            f"At {short['median_minutes']:.1f}-minute cadence, the center-selected wide window gives red minus blue centroids of {vals[0]:+.1f} and {vals[1]:+.1f} min. The measured delay depends on the phase interval.")
    panel(f,.052,.822,'A    The two bands during each event')
    panel(f,.524,.822,'B    The same visit at finer cadence')
    for j,x in enumerate((.107,.583)):
        data=short['series'] if j else t['rate_series']
        seg=data['seg'] if j else np.arange(40)
        for ii,(lo,hi) in enumerate([(1,9),(33,39)]):
            ax=axes(f,x,.646-.153*ii,.36,.116,f'T{ii+1}  (ppm)','Phase from minimum light' if ii else '')
            sl=np.flatnonzero((seg>=lo)&(seg<=hi))
            for tag,(a,b) in WINDOWS.items():
                ax.axvspan(a,b,color='#1C2530' if tag=='wide' else '#263747',zorder=-6)
            for band,color,style,name in [(0,BLUEINK,'-','5.00 to 6.50 µm'),(1,GOLD,'--','10.75 to 11.75 µm')]:
                ax.plot(data['phase'][sl],data['z_ppm'][sl,band],style,color=color,
                        marker='o' if not j else '.',ms=5 if not j else 3,lw=1.35,label=name)
            zero(ax)
            ax.set_xlim(-.18,.16);ax.set_xticks([-.15,-.10,-.05,0,.05,.10,.15])
            if ii==0:
                ax.tick_params(labelbottom=False);key(ax,2)
    a,b=WINDOWS['wide'];u,v=WINDOWS['narrow']
    label(f,.052,.417,f"Shading   {a:+.4f} to {b:+.4f}    /    lighter   {u:+.4f} to {v:+.4f}    /    T2 ends at +{t['end_phase_T2']:.4f}.",10.)
    label(f,.524,.417,f"Extended T1 (RATE 2 to 8)   {t['rate']['extended_T1']['lag_min']:+.1f} ± {t['rate_blocks']['L4']['lag_min']['extended_T1']['sd']:.1f} min   (1σ, {t['rate_blocks']['L4']['block_bins']}-segment blocks).",10.)
    rule(f,.392)
    panel(f,.052,.365,'C    The red to blue depth ratio rises')
    ax=axes(f,.107,.166,.36,.145,'Red / blue','Phase from minimum light')
    z=t['rate_series']['z_ppm']
    for ix,c,m,n in [(np.arange(1,10),GOLD,'o','T1'),(np.arange(33,40),BLUEINK,'s','T2')]:
        valid=ix[z[ix,0]>300.]
        ax.plot(g['ph'][valid],z[valid,1]/z[valid,0],marker=m,color=c,ls='-' if n=='T1' else '--',label=n)
        bad=ix[z[ix,0]<=300.]
        if len(bad):
            ax.plot(g['ph'][bad],np.full(len(bad),-.35),ls='none',marker='x',ms=6,color=c,label='Excluded, blue ≤ 300 ppm')
    ax.set_xlim(-.18,.16)
    key(ax,3,fontsize=9.5)
    excluded=np.flatnonzero(z[1:10,0]<=300.)+1
    label(f,.052,.089,'Crosses mark omitted ratios at T1 segments '+', '.join(map(str,excluded))+'. Only the phase of a cross carries data.',9.7)
    panel(f,.524,.365,'D    Disjoint zones, with only T1 at the far end')
    ax=axes(f,.582,.166,.364,.145,'Depth / red mean','Wavelength (µm)')
    ticks(ax)
    for (name,item),c,style,title in zip(d['zones'].items(),[MUTED,INK,GOLD,BLUEINK],[':',(0,(6,3)),'-',(0,(3,1,1,1))],['Early','Core','Late','Far T1']):
        ax.plot(MIDS,item['joint']['normalized_by_four_red'],ls=style,lw=2.,color=c,label=title)
    key(ax,4,fontsize=9.5)
    q=[v['joint']['models']['Z738_8'] for v in d['zones'].values()]
    label(f,.524,.106,f'Each curve uses the {len(RED)} red channels. Conditional 738 K, f = 0.8 plus gray losses',9.5)
    label(f,.524,.083,'χ²  '+ ' / '.join(f"{r['gray_plus_one_chi2']:.1f}" for r in q)+f". Far T1 selects {q[-1]['gray_plus_one_radius_um']:.2f} µm on a {A_GRID[0]:.2f} to {A_GRID[-1]:.0f} µm grid.",9.5)
    return save(f,2)

def forensics(g,d,c,ev):
    null=c['overlapping'];blocks=c['disjoint']
    f=page(3,'The contrast survives, while the mineral ranking shifts',
        f"All {len(g['method_rows'])} reductions share detector data. Held-out tests refit the traces, background, trend and covariance. Some controls receive a mineral label at much lower contrast.")
    panel(f,.052,.822,'A    The background varies across columns')
    ax=axes(f,.108,.563,.35,.192,'Median background (DN/s)','Detector column, zero-based')
    ax.plot(np.arange(10,70),g['bkg_prof'],color=INK,marker='.',ms=5)
    for j,(a,b) in enumerate(ev['pipeline_sky_columns_0']):
        ax.axvspan(a-.5,b+.5,alpha=.21,color=BLUEINK,label='Pipeline sky strips' if not j else None)
    a,b=ev['source_columns_0']
    ax.axvspan(a-.5,b+.5,alpha=.2,color=GOLD,label='Source aperture')
    key(ax,2)
    lo,hi=g['rows_12'][[0,-1]]
    label(f,.052,.484,f"Rows {lo} to {hi}   /   {g['wave_row'][hi]:.3f} to {g['wave_row'][lo]:.3f} µm. The fitted sky controls use columns 18 to 25 and 58 to 66.",9.7)
    panel(f,.525,.822,'B    One contrast, several reductions')
    ax=axes(f,.648,.549,.295,.225,'','Contrast C (ppm)')
    names=['Primary','Include 12 to 17','Gaussian','Box ±3','Box ±4','Line','Quadratic','Local','A/B','B','Left sky','Right sky']
    data=g['method_rows']+g['controls']
    assert len(names)==len(data)
    for i,r in enumerate(data):
        color=GOLD if i<len(g['method_rows']) else BLUEINK
        ax.errorbar(r['C_ppm'],-i,xerr=r['C_err_ppm'],fmt='o' if i<len(g['method_rows']) else 's',ms=4.5,color=color,capsize=3)
    ax.axvline(0,color=RUL,zorder=-2)
    ax.set_yticks(-np.arange(len(names)),names,fontsize=9.5)
    ax.margins(y=.05,x=.06)
    label(f,.525,.484,f'Bars use the out-of-transit scatter. The {len(g["controls"])} lower rows test the companion and sky.',9.7)
    rule(f,.46)
    panel(f,.052,.429,'C    Held-out windows can mimic weaker features')
    vals=np.array([v['C_ppm'] for v in null['rows']])
    marks=[c[k]['C_ppm'] for k in ('B','skyL','skyR')]
    ax=axes(f,.108,.259,.35,.098,'Count')
    ax.hist(vals,bins=19,color=MUTED,lw=.6,edgecolor=BG)
    for j,(v,sty,name) in enumerate(zip(marks,['--','-',':'],['B','Left sky','Right sky'])):
        ax.axvline(v,color=BLUEINK if j!=1 else GOLD,ls=sty,lw=2,label=name)
    key(ax,3)
    ax.tick_params(labelbottom=False)
    ax2=axes(f,.108,.169,.35,.054,'Disjoint','Contrast C (ppm)')
    blk=[q['C_ppm'] for q in blocks['rows']]
    ax2.plot(blk,np.arange(1,len(blk)+1),marker='o',ms=5,color=GOLD,ls='none')
    ax2.set_yticks(np.arange(1,len(blk)+1,2))
    x=np.r_[vals,marks,blk]
    limits=[x.min()-80,x.max()+80]
    ax.set_xlim(limits);ax2.set_xlim(limits)
    label(f,.052,.105,f"C ≥ {c['target']['C_ppm']:,.0f} ppm    /    {null['at_or_above']['C_ppm']} of {null['n']} overlapping trials (top), {blocks['at_or_above']['C_ppm']} of {blocks['n']} disjoint trials (bottom).",9.6)
    label(f,.052,.082,'Each marker below the histogram represents a different held-out block in time order.',9.6)
    panel(f,.525,.429,'D    Grain shape changes the preferred template')
    colors=[INK,BLUEINK,GOLD,MUTED]; styles=[':',(0,(6,3)),'-',(0,(3,1,1,1))]
    ys=np.array([list(r['chi2'][f'Z{T}_{suffix}'] for suffix in (6,8) for T in (300,551,738,928)) for r in d['shifts']])
    for j,suffix in enumerate((6,8)):
        ax=axes(f,.581,.279-.125*j,.36,.086,f'χ²   f = 0.{suffix}','Model feature shift (µm)' if j else '')
        for temp,c1,style in zip([300,551,738,928],colors,styles):
            ax.plot([v['shift_um'] for v in d['shifts']],[v['chi2'][f'Z{temp}_{suffix}'] for v in d['shifts']],
                    color=c1,ls=style,lw=1.8,marker='.',ms=5.5,label=f'{temp} K')
        ax.set_ylim(ys.min()-20,ys.max()+20)
        ax.axvline(0,color=RUL,lw=1.,zorder=-5)
        if j==0:
            ax.tick_params(labelbottom=False);key(ax,4,fontsize=9.5)
    label(f,.525,.082,'Positive shifts move features to longer wavelengths. Offsets are stress tests.',9.6)
    return save(f,3)

def draw(g,d,t,c,ev):
    from timing import phase
    t['end_phase_T2']=phase(g['bjd'][-1])
    return [spectrum(g,d),timing_plate(g,d,t),forensics(g,d,c,ev)]

