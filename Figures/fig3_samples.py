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
from matplotlib.ticker import MaxNLocator
import clock_readout_validation as engine

OUT = Path(__file__).resolve().parent
MASTER_SEED = 2026120503
OCCUPANCIES = np.array([.05, .10, .20, .30, .50, .70, .80, .90, .95])
N = 40_000
T, K_MINUS, KD, R = 200., 1., 1., .2
SCATTER_COUNT = 1500
GRAY, GOLD = '#888888', '#c5a547'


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
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'pdf.fonttype':42,
                         'axes.linewidth':.75,'xtick.labelsize':7.3,'ytick.labelsize':7.3})
    data=np.load(out/'fig3_samples.npz',allow_pickle=False)
    fig=plt.figure(figsize=(533.133/72,3.1))
    histogram_rows=[]
    bins=np.linspace(0,2.4,401)
    selected=data['scatter_indices']
    for col,(letter,ps,title) in enumerate((('A',(.90,.95),'High occupancy'),('B',(.10,.05),'Low occupancy'))):
        left=.08+.49*col
        ax=fig.add_axes([left,.19,.28,.54])
        top=fig.add_axes([left,.76,.28,.18],sharex=ax)
        right=fig.add_axes([left+.295,.19,.075,.54],sharey=ax)
        for p,color in zip(ps,(GRAY,GOLD)):
            i=int(np.flatnonzero(np.isclose(data['p'],p,rtol=0,atol=1e-14))[0])
            yb,yu=data['bound_readout'][i],data['unbound_readout'][i]
            ax.scatter(yb[selected],yu[selected],s=2.2,alpha=.43,c=color,edgecolors='none',rasterized=True)
            xx=np.linspace(0,2.4,200)
            ax.plot(xx,(1-p)/p*xx,':',lw=.8,color=color,alpha=.7)
            ax.plot(p,1-p,'s',ms=5,mfc='white',mec=color,mew=1,zorder=6)
            for state,values,marginal,orientation in [('bound',yb,top,'vertical'),('unbound',yu,right,'horizontal')]:
                counts,_=np.histogram(values,bins=bins)
                density=counts/(len(values)*np.diff(bins))
                if orientation=='vertical':marginal.stairs(density,bins,fill=True,color=color,alpha=.65,lw=0)
                else:marginal.stairs(density,bins,orientation='horizontal',fill=True,color=color,alpha=.65,lw=0)
                for j,count in enumerate(counts):
                    histogram_rows.append(dict(panel=letter,p=p,readout=state,left=bins[j],right=bins[j+1],count=int(count),density=density[j]))
                assert counts.sum()==len(values),'Histogram range excludes samples'
        ax.plot([0,1],[1,0],'--',lw=.9,color='.55',zorder=2)
        if col==0:
            ax.set(xlim=(.35,1.8),ylim=(.015,.21))
            ax.text(.05,.73,r'$p=0.90$',transform=ax.transAxes,color=GRAY,fontsize=7.1)
            ax.text(.69,.13,r'$p=0.95$',transform=ax.transAxes,color=GOLD,fontsize=7.1)
            ax.text(.36,.91,'exact clock: '+r'$Y_B+Y_U=1$',transform=ax.transAxes,color='.5',fontsize=6.4)
        else:
            ax.set(xlim=(.005,.23),ylim=(.35,1.8))
            ax.text(.58,.71,r'$p=0.10$',transform=ax.transAxes,color=GRAY,fontsize=7.1)
            ax.text(.09,.17,r'$p=0.05$',transform=ax.transAxes,color=GOLD,fontsize=7.1)
            ax.text(.36,.04,'exact clock: '+r'$Y_B+Y_U=1$',transform=ax.transAxes,color='.5',fontsize=6.4)
        ax.set(xlabel=r'bound-time readout $Y_B=T_B/T_v$',ylabel=r'unbound-time readout $Y_U=T_U/T_v$')
        ax.spines[['top','right']].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.tick_params(length=3,pad=2)
        top.axis('off');right.axis('off')
        fig.text(left-.065,.958,letter,weight='bold',fontsize=10)
        fig.text(left+.005,.958,title+rf', $p={ps[0]:.2f},\ {ps[1]:.2f}$',fontsize=8)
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
