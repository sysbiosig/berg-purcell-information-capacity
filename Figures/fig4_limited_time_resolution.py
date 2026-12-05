"""Figure 4: limited time resolution. All capacities are asymptotic offsets."""
from pathlib import Path
from math import atan, cos, log, pi, sqrt, tanh
import importlib.util
import json
import sys
sys.dont_write_bytecode = True
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
SOURCE = OUT

def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result

old = module('readout_capacity', SOURCE/'readout_capacity.py')
errors = module('original_fig3_errors', SOURCE/'figA_errors.py')
COLORS = dict(old.SAMPLING_INTERVALS)
IDEAL = old.STYLES['ideal'][0]
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':8.3,
                     'pdf.fonttype':42, 'axes.linewidth':.75,
                     'xtick.labelsize':7.6, 'ytick.labelsize':7.6})

def axes_style(ax, title):
    ax.spines[['right','top']].set_visible(False)
    ax.set_title(title, loc='left', fontsize=9.3, fontweight='bold', pad=8)
    ax.tick_params(length=3, pad=3)
    ax.set_axisbelow(True)

def volume(eps,lo=0,hi=pi/2):
    return quad(lambda th:2*sqrt(old.KT/eps)*sqrt(tanh(eps/(2*cos(th)**2))),
                lo,hi,epsabs=2e-11,epsrel=2e-11,limit=200)[0]

def new_fig4():
    local = np.geomspace(.01,1e5,701)
    xmax = np.geomspace(.1,1e5,481)
    inverse = np.geomspace(10,1e6,201)
    plateau = np.array([np.log2(volume(1/z)/old.NORM) for z in inverse])
    approx = .5*np.log2(old.KT/(4*pi*np.e))+np.log2(np.log(inverse)+4)
    caps = {eps:np.log2([old.area(x,'sampling',eps)/old.NORM for x in xmax])
            for eps in COLORS}
    ideal = np.log2([old.area(x,'ideal')/old.NORM for x in xmax])
    # Verify every stored reference point with tolerance for floating-point roundoff.
    original=np.genfromtxt(SOURCE/'fig3_fig4_reference_curves.csv',delimiter=',',names=True)
    np.testing.assert_allclose(original['cmax_over_Kd'],xmax,rtol=1e-12,atol=0)
    for eps in COLORS:
        np.testing.assert_allclose(original['sampling_'+str(eps).replace('.','')],caps[eps],
                                   rtol=1e-10,atol=1e-12)
        for x in (.1,1,100,1e5):
            np.testing.assert_allclose(old.area(x,'sampling',eps),
                volume(eps,atan(sqrt(old.XMIN)),atan(sqrt(x))),rtol=2e-11)
    assert np.max(np.abs(approx-plateau))<.012
    assert np.all(np.diff(plateau)>0)

    fig=plt.figure(figsize=(7.35,5.75))
    g=fig.add_gridspec(2,2,left=.094,right=.974,bottom=.195,top=.935,
                       hspace=.72,wspace=.38,height_ratios=(.86,1.15))
    a=fig.add_subplot(g[0,:]); b=fig.add_subplot(g[1,0]); c=fig.add_subplot(g[1,1])
    for ax,title in ((a,'A   Relative sensing precision at high concentration'),
                     (b,'B   Capacity saturation'),
                     (c,'C   Benefit of finer time resolution')):
        axes_style(ax,title)
        ax.set_xscale('log'); ax.minorticks_off()
        ax.grid(axis='y',lw=.45,color='.9')
    a.plot(local,[old.weight(log(x),'ideal') for x in local],'--',color=IDEAL,lw=1.4)
    for eps,color in COLORS.items():
        a.plot(local,[old.weight(log(x),'sampling',eps) for x in local],color=color,lw=1.8)
        b.plot(xmax,caps[eps],color=color,lw=1.8)
    a.set(xlim=(.01,1e5),ylim=(0,2.68),xticks=10.**np.arange(-2,6),
          yticks=(0,.5,1,1.5,2,2.5),xlabel=r'Concentration $c/K_d$',
          ylabel='Relative sensing precision\n'+r'$c\sqrt{\mathcal{I}(c)}$')
    a.text(.022,.94,'Bound = unbound',transform=a.transAxes,va='top',fontsize=8,color='.25')
    a.text(.99,.94,'Ideal BP occupancy: constant relative precision',transform=a.transAxes,
           ha='right',va='top',fontsize=7.7,color=IDEAL)
    b.plot(xmax,ideal,'--',color=IDEAL,lw=1.4)
    b.set(xlim=(.1,1e5),ylim=(-3.6,3.45),xticks=10.**np.arange(-1,6,2),
          yticks=(-3,-2,-1,0,1,2,3),xlabel=r'Upper concentration $c_{\max}/K_d$',
          ylabel=r'Asymptotic offset $C_A^*$ (bits)')
    b.text(.04,.95,'Bound = unbound',transform=b.transAxes,fontsize=7.8,va='top',color='.25')
    c.plot(inverse,plateau,color='#194c3c',lw=1.65,label='Numerical FI integral')
    ids=np.arange(0,len(inverse),20)
    c.plot(inverse[ids],approx[ids],ls='none',marker='o',ms=4,mfc='white',
           mec='#a75719',mew=.9,label='Compact formula (Eq. 16)')
    c.set(xlim=(10,1e6),ylim=(1.55,3.4),xticks=10.**np.arange(1,7),
          yticks=(1.5,2,2.5,3),xlabel=r'Inverse time resolution $1/(k_-\Delta)$',
          ylabel=r'Full-range offset $C_A^*$ (bits)')
    c.legend(loc='upper left',frameon=False,fontsize=6.9,borderaxespad=.3,
             handlelength=1.8,labelspacing=.4)
    doubling_gain=np.log2(1+np.log(2)/(np.log(100)+4))
    annotation_r=np.array([100.,200.])
    annotation_c=.5*np.log2(old.KT/(4*pi*np.e))+np.log2(np.log(annotation_r)+4)
    c.plot(annotation_r,annotation_c,ls='none',marker='o',ms=4,mfc='white',
           mec='#a75719',mew=.9)
    c.annotate(r'Halving $\Delta$ at $k_-\Delta=0.01$:'+'\n'+
               rf'$+{doubling_gain:.3f}$ bits',
               xy=(sqrt(100*200),float(np.mean(annotation_c))),
               xytext=(.97,.13),textcoords='axes fraction',ha='right',va='bottom',
               fontsize=7.1,color='.3',linespacing=1.35,
               arrowprops=dict(arrowstyle='-',lw=.65,color='.55',shrinkB=5))
    handles=[Line2D([],[],color=color,lw=1.8,label=f'{eps:g}') for eps,color in COLORS.items()]
    handles.append(Line2D([],[],color=IDEAL,ls='--',lw=1.4,label='Ideal BP occupancy'))
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.54,.052),ncol=4,
               frameon=False,fontsize=8,handlelength=2.5,columnspacing=1.6,
               title=r'Time resolution $k_-\Delta$',title_fontsize=8)
    crop=Bbox.from_bounds(0, 0.2, fig.get_figwidth(), fig.get_figheight()-0.2)
    fig.savefig(OUT/'fig4_limited_time_resolution.pdf',bbox_inches=crop,pad_inches=0)
    fig.savefig(OUT/'fig4_limited_time_resolution.png',dpi=210,bbox_inches=crop,pad_inches=0)
    plt.close(fig)
    np.savetxt(OUT/'fig4_resolution_comparison.csv',np.column_stack([inverse,plateau,approx]),
               delimiter=',',header='inverse_kDelta,numerical_FI_integral,Eq16_rounded',comments='')
    checks={'all_reference_capacity_points_match':True,
            'reference_grid_rtol':1e-12,'reference_capacity_rtol':1e-10,
            'reference_capacity_atol_bits':1e-12,
            'maximum_reference_capacity_difference_bits':float(max(np.max(np.abs(original['sampling_'+str(eps).replace('.','')]-caps[eps])) for eps in COLORS)),
            'independent_quadrature_agrees':True,
            'max_Eq16_difference_bits':float(np.max(np.abs(approx-plateau))),
            'halving_Delta_gain_at_kDelta_001_bits':float(doubling_gain),
            'N':1,'kT':old.KT,'cmin_over_Kd_panel_B':old.XMIN,
            'scope':'Leading long-window asymptotic offsets; not exact finite-count channel capacities.'}
    (OUT/'fig4_resolution_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks,indent=2))

if __name__ == "__main__":
    new_fig4()
