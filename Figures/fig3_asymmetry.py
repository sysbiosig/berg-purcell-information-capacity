"""Figure 3 C-F. Uses the archived Fig. 3 sample standard deviations; then compile fig3_asymmetry.tex."""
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
errors = module('fig3_errors', SOURCE/'figA_errors.py')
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

def lower_fig3():
    fig, axs = plt.subplots(2, 2, figsize=(533.133/72, 4.35))
    fig.subplots_adjust(left=.083, right=.975, top=.93, bottom=.19,
                        hspace=.50, wspace=.41)
    ac, ad, ae, af = axs.flat
    x = np.geomspace(.01,100,601)
    p = x/(1+x)
    occ = errors.occupancy_sds(p)
    pm, sim = errors.MC[:,0], errors.MC[:,1:].T
    for ax, xx, yy, mx, my, cross in (
        (ac,p,occ,pm,sim,.5),
        (ad,x,occ/(1-p)**2,pm/(1-pm),sim/(1-pm)**2,1)):
        ax.set_yscale('log')
        ax.tick_params(which='minor',length=0)
        ax.axvline(cross,color='.65',ls=':',lw=.8)
        for j, m in enumerate(('bound','unbound','ideal')):
            color, ls = old.STYLES[m]
            ax.plot(xx,yy[j],color=color,ls=ls,lw=1.5 if j<2 else 1.2)
        for y,color in zip(my,(errors.BOUND,errors.UNBOUND)):
            ax.plot(mx,y,'o',ms=3.2,mfc='white',mec=color,mew=.8)
    axes_style(ac,'C   Occupancy error')
    axes_style(ad,'D   Concentration error')
    ac.set(xlabel=r'Occupancy $p$',ylabel=r'Occupancy SD $\delta p$',
           xlim=(0,1),ylim=(.00075,.36),xticks=(0,.25,.5,.75,1))
    ad.set(xscale='log',xlabel=r'Concentration $c/K_d$',
           ylabel=r'Concentration uncertainty $\delta c/K_d$',xlim=(.01,100),
           ylim=(.006,4200),yticks=(.01,.1,1,10,100,1000))

    xx = np.geomspace(.01,1e4,601)
    xmax = np.geomspace(.1,1e5,481)
    for m in ('bound','unbound','ideal'):
        old.curve(ae,xx,np.array([old.weight(log(z),m) for z in xx]),m)
        old.curve(af,xmax,np.log2([old.area(z,m)/old.NORM for z in xmax]),m)
    axes_style(ae,'E   Relative sensing precision')
    axes_style(af,'F   Capacity over concentration range')
    for ax in (ae,af):
        ax.set_xscale('log')
        ax.minorticks_off()
        ax.grid(axis='y',lw=.45,color='.9')
    ae.set(xlabel=r'Concentration $c/K_d$',ylabel='Relative sensing precision\n'+r'$c\sqrt{\mathcal{I}(c)}$',
           xlim=(.01,1e4),ylim=(0,2.72),xticks=10.**np.arange(-2,5,2),
           yticks=(0,.5,1,1.5,2,2.5))
    ae.axvline(1,ymax=.83,color='.65',ls=':',lw=.8)
    ae.text(.025,.94,r'Equal precision at $c=K_d$',transform=ae.transAxes,
            fontsize=7.3,va='top',color='.3')
    af.set(xlabel=r'Upper concentration $c_{\max}/K_d$',
           ylabel=r'Asymptotic offset $C_A^*$ (bits)',
           xlim=(.1,1e5),ylim=(-3.6,3.35),xticks=10.**np.arange(-1,6,2),
           yticks=(-3,-2,-1,0,1,2,3))
    cross = brentq(lambda z:old.area(z,'bound')-old.area(z,'unbound'),1,100)
    old.point(af,(cross,np.log2(old.area(cross,'bound')/old.NORM)),(18,-1.8),
              'Equal capacities\n'+r'$c_{\max}\simeq6.37K_d$')
    handles=[Line2D([],[],color=old.STYLES[m][0],ls=old.STYLES[m][1],lw=1.6)
             for m in ('bound','unbound','ideal')]
    handles.append(Line2D([],[],ls='none',marker='o',ms=3.2,mfc='white',mec=IDEAL))
    fig.legend(handles,['Bound time','Unbound time','Ideal BP occupancy','Simulation'],
               loc='lower center',bbox_to_anchor=(.52,.052),ncol=4,
               frameon=False,fontsize=7.7,columnspacing=1.2,handlelength=2.3)
    crop=Bbox.from_bounds(0, 0.14, fig.get_figwidth(), fig.get_figheight()-0.14)
    fig.savefig(OUT/'fig3_lower_four_panels.pdf',bbox_inches=crop,pad_inches=0)
    plt.close(fig)

if __name__ == "__main__":
    lower_fig3()
