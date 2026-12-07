"""Simulate and archive Fig. 3A-D, then draw the joint/marginal panels.

Reuses the archived direct Gillespie simulator in clock_readout_validation.py.
Run without options to regenerate samples, or --plot-only to use saved samples.
The log-normal normalization factor Z has mean 1 and coefficient of variation 0.2.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime, timezone

import numpy as np
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import clock_readout_validation as engine

OUT = Path(__file__).resolve().parent
MASTER_SEED = 2026120503
OCCUPANCIES = np.array([.05, .10, .20, .30, .50, .70, .80, .90, .95])
N = 40_000
T, K_MINUS, KD, R = 200., 1., 1., .2
SCATTER_COUNT = 1500
GRAY, GOLD = '#4c4c4c', '#c4951b'


def finite_window_variance(p):
    q = 1-p
    at = K_MINUS*T/q
    return 2*p*q/at * (1+np.expm1(-at)/at)


def simulate(out):
    assert (engine.N_TRAJECTORIES,engine.T,engine.K_MINUS,engine.KD)==(N,T,K_MINUS,KD)
    streams = np.random.SeedSequence(MASTER_SEED).spawn(2*len(OCCUPANCIES))
    fields = ('bound_time','unbound_time','clock_factor_Z','clock_readout_Tv',
              'bound_readout','unbound_readout','initial_bound','switch_count')
    raw = {name:[] for name in fields}
    rows, checks = [], []
    sigma = np.sqrt(np.log1p(R*R))
    for i,p in enumerate(OCCUPANCIES):
        q = 1-p
        rng = np.random.Generator(np.random.PCG64(streams[2*i]))
        clock_rng = np.random.Generator(np.random.PCG64(streams[2*i+1]))
        tb,tu,initial,switches = engine.simulate_receptor(KD*p/q,rng)
        z = clock_rng.lognormal(-.5*sigma*sigma,sigma,N)
        tv = T/z
        yb,yu = z*tb/T,z*tu/T
        for key,value in zip(fields,(tb,tu,z,tv,yb,yu,initial,switches)):
            raw[key].append(value)
        np.testing.assert_allclose(tb+tu,T,rtol=0,atol=2e-10)
        np.testing.assert_allclose(yb+yu,z,rtol=1e-14,atol=2e-12)
        np.testing.assert_allclose(yb/(yb+yu),tb/T,rtol=0,atol=2e-12)
        v = finite_window_variance(p)
        point={'p':float(p),
               'occupancy':engine.moment_check(tb/T,p,v),
               'clock_factor':engine.moment_check(z,1,R*R),
               'bound_readout':engine.moment_check(yb,p,(1+R*R)*v+R*R*p*p),
               'unbound_readout':engine.moment_check(yu,q,(1+R*R)*v+R*R*q*q)}
        for name in ('occupancy','clock_factor','bound_readout','unbound_readout'):
            assert abs(point[name]['mean_z'])<6,(p,name,point[name])
            assert abs(point[name]['variance_z'])<6,(p,name,point[name])
        checks.append(point)
        b,u=point['bound_readout'],point['unbound_readout']
        rows.append(dict(p=float(p),c_over_Kd=float(p/q),trajectories=N,
                         bound_mean=b['sample_mean'],unbound_mean=u['sample_mean'],
                         bound_sd=np.sqrt(b['sample_variance']),unbound_sd=np.sqrt(u['sample_variance']),
                         bound_concentration_sd=np.sqrt(b['sample_variance'])/q**2,
                         unbound_concentration_sd=np.sqrt(u['sample_variance'])/q**2,
                         bound_exact_sd=np.sqrt(b['exact_variance']),unbound_exact_sd=np.sqrt(u['exact_variance']),
                         bound_variance_mc_se=b['variance_mc_se'],unbound_variance_mc_se=u['variance_mc_se']))
        print(f'p={p:g}: {N:,} trajectories archived',flush=True)
    np.savez_compressed(out/'fig3_samples.npz',p=OCCUPANCIES,
                        scatter_indices=np.arange(SCATTER_COUNT),
                        **{name:np.stack(values) for name,values in raw.items()})
    engine.write_csv(out/'fig3_simulation_summary.csv',rows)
    record=dict(master_seed=MASTER_SEED,bit_generator='PCG64',
                spawn_keys_receptor_then_clock_per_point=[list(s.spawn_key) for s in streams],
                p=OCCUPANCIES.tolist(),trajectories_per_occupancy=N,total_trajectories=N*len(OCCUPANCIES),
                T=T,k_minus=K_MINUS,Kd=KD,clock_factor_mean=1,clock_factor_cv=R,
                clock_factor_distribution='lognormal(mu=-0.5*log(1+r^2), sigma=sqrt(log(1+r^2)))',
                initial_state='stationary Bernoulli(p)',
                stored_samples='Accumulated state times, common clock factor/readout, both outputs, initial state and switch count; event-time lists are not stored.',
                scatter_selection='First 1500 trajectories in stored order; no filtering or reselection.',
                histograms='All 40000 samples per occupancy; 400 shared bins over [0,2.4] per marginal.',
                estimator='Sample standard deviations (ddof=1); concentration uncertainty divides by (1-p)^2.',
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,
                run_utc=datetime.now(timezone.utc).isoformat(),exact_moment_validation=checks,
                validation_threshold='Absolute mean and variance z scores < 6',
                simulation_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                gillespie_source_sha256=hashlib.sha256(Path(engine.__file__).read_bytes()).hexdigest())
    record['files_sha256']={name:hashlib.sha256((out/name).read_bytes()).hexdigest()
                            for name in ('fig3_samples.npz','fig3_simulation_summary.csv')}
    (out/'fig3_run.json').write_text(json.dumps(record,indent=2)+'\n')


def plot(out):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,
                         'axes.linewidth':.6,'xtick.labelsize':6,'ytick.labelsize':6})
    data=np.load(out/'fig3_samples.npz',allow_pickle=False)
    # Restore the original joint/marginal layout, measured in PDF points.
    # Only presentation changes: use the same archived samples and bins.
    width,height=533.127,217.722
    fig=plt.figure(figsize=(width/72,height/72))
    def axes(x,y,w,h,**kwargs):
        return fig.add_axes([x/width,y/height,w/width,h/height],**kwargs)
    histogram_rows=[]
    bins=np.linspace(0,2.4,401)
    selected=data['scatter_indices']
    for col,(letter,ps,title) in enumerate((('A',(.90,.95),'High occupancy'),('B',(.10,.05),'Low occupancy'))):
        left=43.85625+276.496336*col
        ax=axes(left,33.360727,158.491494,127.509338)
        top=axes(left,165.5,158.491494,32,sharex=ax)
        right=axes(left+163.246239,33.360727,35.6,127.509338,sharey=ax)
        for p,color in zip(ps,(GRAY,GOLD)):
            i=int(np.flatnonzero(np.isclose(data['p'],p,rtol=0,atol=1e-14))[0])
            yb,yu=data['bound_readout'][i],data['unbound_readout'][i]
            ax.scatter(yb[selected],yu[selected],s=2.2,alpha=.48,c=color,edgecolors='none',rasterized=True)
            ax.plot(p,1-p,'s',ms=5,mfc='white',mec=color,mew=1.15,zorder=6)
            for state,values,marginal,orientation in [('bound',yb,top,'vertical'),('unbound',yu,right,'horizontal')]:
                counts,_=np.histogram(values,bins=bins)
                density=counts/(len(values)*np.diff(bins))
                if orientation=='vertical':marginal.stairs(density,bins,fill=True,color=color,alpha=.55,lw=0)
                else:marginal.stairs(density,bins,orientation='horizontal',fill=True,color=color,alpha=.55,lw=0)
                for j,count in enumerate(counts):
                    histogram_rows.append(dict(panel=letter,p=p,readout=state,left=bins[j],right=bins[j+1],count=int(count),density=density[j]))
                assert counts.sum()==len(values),'Histogram range excludes samples'
        ax.plot([0,1],[1,0],'--',lw=1,color='.55',zorder=2)
        if col==0:
            ax.set(xlim=(.3,1.75),ylim=(0,.2),
                   xticks=np.arange(.4,1.7,.2),yticks=np.arange(0,.201,.025))
            ax.text(.35,.11,r'$p=0.90$',color=GRAY,fontsize=7)
            ax.text(1.31,.033,r'$p=0.95$',color=GOLD,fontsize=7)
            ax.annotate('exact clock: '+r'$Y_B+Y_U=1$'+'\n(squares)',
                        xy=(.9,.1),xytext=(1.42,.181),ha='center',va='center',
                        color='.55',fontsize=6,
                        arrowprops=dict(arrowstyle='-',color='.55',lw=.6,shrinkB=5))
            upper_note,side_note='overlapping','separated'
        else:
            ax.set(xlim=(0,.2),ylim=(.3,1.75),
                   xticks=np.arange(0,.201,.05),yticks=np.arange(.4,1.61,.2))
            ax.text(.05,.35,r'$p=0.05$',ha='center',color=GOLD,fontsize=7)
            ax.text(.112,.35,r'$p=0.10$',ha='center',color=GRAY,fontsize=7)
            ax.annotate('exact clock:\n'+r'$Y_B+Y_U=1$'+'\n(squares)',
                        xy=(.193,.807),xytext=(.177,.48),ha='center',va='center',
                        color='.55',fontsize=6,
                        arrowprops=dict(arrowstyle='-',color='.55',lw=.6,shrinkB=2))
            upper_note,side_note='separated','overlapping'
        ax.set(xlabel=r'bound-time readout $Y_B=T_B/T_v$',ylabel=r'unbound-time readout $Y_U=T_U/T_v$')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(length=3,pad=3,width=.6)
        top.axis('off');right.axis('off')
        fig.text((left-25.75625)/width,198.5/height,letter,weight='bold',fontsize=9)
        fig.text(left/width,204.5/height,title+rf', $p={ps[0]:.2f},\ {ps[1]:.2f}$',fontsize=8)
        fig.text((left+163.246239)/width,171.5/height,upper_note,color='.55',fontsize=6)
        fig.text((left+202)/width,(33.360727+127.509338/2)/height,side_note,
                 color='.55',fontsize=6,rotation=90,ha='center',va='center')
    fig.savefig(out/'fig3_readout_distributions.pdf',dpi=300)
    fig.savefig(out/'fig3_readout_distributions.png',dpi=180)
    plt.close(fig)
    engine.write_csv(out/'fig3_histograms.csv',histogram_rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=OUT)
    parser.add_argument('--plot-only',action='store_true')
    args=parser.parse_args();out=args.output_dir.resolve()
    if not out.is_dir():parser.error('Output directory must exist.')
    if not args.plot_only:simulate(out)
    plot(out)
    print('Saved Fig. 3A/B and marginal histograms; C/D read the archived summary.',flush=True)


if __name__=='__main__':main()
