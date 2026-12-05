"""Reproduce Table S1 and Fig. S2 in S1 Text for periodic occupancy observations.

Run with Python, NumPy, SciPy and Matplotlib. No random simulations are used.
The readout is the pooled bound count; capacity brackets concern a finite
input grid, not the continuous-input channel. All numerical parameters are
saved in limited_resolution_checks.json and the accompanying CSV files.
"""
from pathlib import Path
import csv
import json
import math
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
LN2 = math.log(2)
NORM = math.sqrt(2*math.pi*math.e)


def cutoff_log(t, subtract=False):
    z = math.exp(t)
    if subtract and z < 1e-3:
        return -z*z/24 + 19*z**4/5760
    val = math.sqrt(2*math.tanh(z/2)/z)
    return val-1 if subtract else val


def matching_constant(split=1.):
    a = math.log(split)
    return (math.log(4)+a
            +quad(lambda t:cutoff_log(t,True),-40,a,epsabs=1e-12)[0]
            +quad(cutoff_log,a,80,epsabs=1e-12)[0])


def j_integral(eps):
    return 2*math.sqrt(2/eps)*quad(
        lambda theta: math.sqrt(math.tanh(eps/(2*math.cos(theta)**2))),
        0,math.pi/2,epsabs=2e-12,epsrel=2e-12,limit=250)[0]


def j_log_integral(eps):
    def weight(t):
        x=math.exp(t);q=1/(1+x);p=x*q
        return math.sqrt(2*p*q/eps*math.tanh(eps/(2*q)))
    return quad(weight,-65,math.log(1/eps)+80,
                epsabs=2e-11,epsrel=2e-11,limit=250)[0]


def capacity_from_j(j, kt=10., n=1):
    return math.log2(math.sqrt(n*kt/(4*math.pi*math.e))*j)


def variance_factor(z,m):
    """VM and its infinite-lag approximation; z=(k+ c+k-) Delta."""
    vinf=1/np.tanh(np.asarray(z)/2)
    # Algebraically identical to (1-exp(-M*z))/(M*sinh(z)).
    correction=-np.expm1(-m*np.asarray(z))*2*np.exp(-np.asarray(z))
    correction/=m*(-np.expm1(-2*np.asarray(z)))
    return vinf*(1-correction),vinf


def finite_variance_capacity(eps,m,n=1):
    def integrand(theta):
        z=eps/math.cos(theta)**2
        vm,_=variance_factor(z,m)
        return 1/math.sqrt(float(vm))
    volume=2*math.sqrt(n*m)*quad(integrand,0,math.pi/2,
                        epsabs=2e-11,epsrel=2e-11,limit=250)[0]
    return math.log2(volume/NORM)


def count_channel(xs,eps,m):
    """Stationary Markov count likelihood, including all correlations."""
    xs=np.asarray(xs);q=1/(1+xs);p=xs*q
    rho=np.exp(-eps*(1+xs));flip=-np.expm1(-eps*(1+xs))
    puu=q+p*rho;pub=p*flip;pbu=q*flip;pbb=p+q*rho
    u=np.zeros((len(xs),m+1));b=np.zeros_like(u)
    u[:,0]=q;b[:,1]=p
    for j in range(1,m):
        un=u[:,:j+1]*puu[:,None]+b[:,:j+1]*pbu[:,None]
        bn=u[:,:j+1]*pub[:,None]+b[:,:j+1]*pbb[:,None]
        u.fill(0);b.fill(0)
        u[:,:j+1]=un;b[:,1:j+2]=bn
    result=u+b
    assert np.max(np.abs(result.sum(axis=1)-1))<2e-11
    return result/result.sum(axis=1,keepdims=True)


def capacity_bracket(channel,tol=3e-5,maxiter=150000):
    """MI lower bound and information-radius upper bound on this grid."""
    a=np.sum(channel*np.log(np.maximum(channel,1e-300)),axis=1)
    w=np.full(len(channel),1/len(channel))
    for it in range(maxiter):
        marginal=np.einsum('i,ij->j',w,channel,optimize=False)
        d=a-np.einsum('ij,j->i',channel,np.log(np.maximum(marginal,1e-300)),optimize=False)
        lower=float(w@d)/LN2;upper=float(d.max())/LN2
        if upper-lower<tol:
            return dict(lower_bits=lower,upper_bits=upper,
                        gap_bits=upper-lower,iterations=it+1)
        w*=np.exp(d-d.max());w/=w.sum()
    raise RuntimeError(f'Capacity iteration failed to converge: gap {upper-lower}')


def write_csv(name,rows):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def main():
    kappa=matching_constant()
    assert abs(kappa-matching_constant(2))<1e-11
    assert abs(kappa-3.9659131377229)<1e-10
    rows=[]
    for eps in [1e-4,.001,.01,.1]:
        j=j_integral(eps);j2=j_log_integral(eps)
        assert abs(j-j2)<1e-9
        full=capacity_from_j(j)
        small=capacity_from_j(math.log(1/eps)+kappa)
        rounded=capacity_from_j(math.log(1/eps)+4)
        rows.append(dict(epsilon=eps,J=j,integral_bits=full,
                         small_epsilon_bits=small,rounded_bits=rounded,
                         rounding_only_bits=rounded-small,
                         rounded_minus_integral_bits=rounded-full))
    write_csv('limited_resolution_table.csv',rows)
    table=[r'\begin{tabular}{cccc}',r'\toprule',
           r'$\epsilon$ & FI integral & Expansion with $\kappa$ & Rounded Eq.~16\\',r'\midrule']
    table.extend(f"{r['epsilon']:g} & {r['integral_bits']:.6f} & {r['small_epsilon_bits']:.6f} & {r['rounded_bits']:.6f} "+r'\\' for r in rows)
    table.extend([r'\bottomrule',r'\end{tabular}'])
    (OUT/'limited_resolution_table.tex').write_text('\n'.join(table)+'\n')

    eps=.1;xs=np.geomspace(.01,100,241);check_x=np.array([.05,.2,1.,5.,20.])
    variance_rows=[];moment_checks=[]
    for m in [10,100,1000]:
        vm,vi=variance_factor(eps*(1+xs),m)
        error=1-vm/vi
        assert np.all(error>=-1e-14)
        assert np.all(error<=1/(m*eps*(1+xs))+1e-14)
        for x,e in zip(xs,error):
            variance_rows.append(dict(M=m,epsilon=eps,kT=m*eps,x=float(x),relative_variance_correction=float(e)))
        mat=count_channel(check_x,eps,m);y=np.arange(m+1)/m
        mu=mat@y
        var=np.sum(mat*(y[None,:]-mu[:,None])**2,axis=1)
        p=check_x/(1+check_x);q=1/(1+check_x)
        vmc,vic=variance_factor(eps*(1+check_x),m)
        theory=p*q/m*vmc
        np.testing.assert_allclose(mu,p,rtol=0,atol=2e-12)
        np.testing.assert_allclose(var,theory,rtol=2e-10,atol=1e-14)
        for i,x in enumerate(check_x):
            rho=math.exp(-eps*(1+x));r=np.arange(1,m)
            summation=p[i]*q[i]/m**2*(m+2*np.sum((m-r)*rho**r))
            assert abs(summation-theory[i])<1e-12
            moment_checks.append(dict(M=m,x=float(x),variance_count=float(var[i]),variance_formula=float(theory[i]),relative_correction=float(1-var[i]/(p[i]*q[i]/m*vic[i]))))
    write_csv('limited_resolution_variance.csv',variance_rows)

    caps=[]
    for m in [10,40,100,400]:
        for grid in [161,321]:
            grid_x=np.exp(np.linspace(-14,14,grid))
            mat=count_channel(grid_x,eps,m)
            endpoints=np.zeros((2,m+1));endpoints[0,0]=1;endpoints[1,-1]=1
            result=capacity_bracket(np.vstack([endpoints[:1],mat,endpoints[1:]]))
            result.update(M=m,epsilon=eps,kT=m*eps,interior_grid_size=grid,
                          long_window_FI_bits=capacity_from_j(j_integral(eps),m*eps),
                          finite_variance_FI_bits=finite_variance_capacity(eps,m),
                          finite_output_bound_bits=math.log2(m+1))
            assert 1-1e-10<=result['lower_bits']<=result['upper_bits']<=math.log2(m+1)+1e-10
            caps.append(result)
            print('Finite-grid capacity:',json.dumps(result),flush=True)
    grid_change=max(abs(caps[i+1]['lower_bits']-caps[i]['lower_bits']) for i in range(0,len(caps),2))
    assert grid_change<.001
    write_csv('limited_resolution_count_capacity.csv',caps)

    # Check the degenerate one-observation channel: exactly one bit on the
    # full concentration axis when the two limiting inputs are admitted.
    mat=count_channel(np.array([.1,1,10]),eps,1)
    degenerate=capacity_bracket(np.vstack([np.eye(2),mat]),tol=1e-8)
    assert abs(degenerate['lower_bits']-1)<1e-8

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                         'axes.linewidth':.8,'xtick.labelsize':8,'ytick.labelsize':8})
    fig,ax=plt.subplots(1,2,figsize=(7.1,3.2))
    fig.subplots_adjust(left=.095,right=.985,bottom=.19,top=.87,wspace=.33)
    for a in ax:
        a.spines[['top','right']].set_visible(False);a.set_xscale('log')
        a.grid(axis='y',color='.90',lw=.5);a.minorticks_off()
    ax[0].set_title('A   Finite-window variance',loc='left',fontsize=10,fontweight='bold',pad=10)
    for m,color in zip([10,100,1000],['#174f3b','#37966b','#8ac4a2']):
        subset=[r for r in variance_rows if r['M']==m]
        ax[0].plot(xs,[100*r['relative_variance_correction'] for r in subset],color=color,lw=1.7,label=rf'$k_-T={m*eps:g}$')
        checks=[r for r in moment_checks if r['M']==m]
        ax[0].plot(check_x,[100*r['relative_correction'] for r in checks],ls='none',marker='o',ms=4,mfc='white',mec=color)
    ax[0].set(xlabel=r'Concentration $c/K_d$',ylabel='Variance correction (%)',
              xlim=(.01,100),ylim=(-1.5,65),yticks=[0,20,40,60])
    ax[0].legend(frameon=False,fontsize=8,loc='upper right')
    ax[1].set_title('B   Finite-count capacity',loc='left',fontsize=10,fontweight='bold',pad=10)
    fine=[r for r in caps if r['interior_grid_size']==321]
    kt=np.array([r['kT'] for r in fine])
    lower=np.array([r['lower_bits'] for r in fine]);upper=np.array([r['upper_bits'] for r in fine])
    ax[1].errorbar(kt,(lower+upper)/2,yerr=(upper-lower)/2,color='#174f3b',marker='o',mfc='white',ms=4,lw=1.5,capsize=2,label='Count channel (grid)')
    smooth=np.geomspace(1,40,120)
    ax[1].plot(smooth,[capacity_from_j(j_integral(eps),v) for v in smooth],color='.35',ls='--',lw=1.4,label='Long-window FI')
    ax[1].plot(kt,[r['finite_variance_FI_bits'] for r in fine],color='#b16b2b',ls=':',marker='s',mfc='white',ms=3.5,lw=1.5,label='Finite-variance FI')
    ax[1].set(xlabel=r'Observation time $k_-T$',ylabel='Capacity (bits)',
              xlim=(.9,45),ylim=(-.05,3.3),xticks=[1,4,10,40],xticklabels=['1','4','10','40'])
    ax[1].legend(frameon=False,fontsize=7.6,loc='lower right')
    fig.savefig(OUT/'Fig_S2_limited_resolution.pdf')
    fig.savefig(OUT/'Fig_S2_limited_resolution.png',dpi=200)
    plt.close(fig)
    results=dict(kappa=kappa,constant_check=abs(kappa-matching_constant(2)),
                 capacity_table=rows,variance_moment_checks=moment_checks,
                 finite_grid_capacities=caps,max_grid_refinement_change_bits=grid_change,
                 single_observation_capacity_check=degenerate,
                 N=1,variance_figure_epsilon=eps,
                 capacity_grid_log_x_limits=[-14,14],
                 scope='Grid bounds bracket only finite-grid capacity. FI values are approximations, not exact capacities or universal lower bounds.')
    (OUT/'limited_resolution_checks.json').write_text(json.dumps(results,indent=2)+'\n')
    (OUT/'limited_resolution_grid_change.tex').write_text(f'{grid_change:.6f}')
    print(json.dumps({'kappa':kappa,'max_grid_refinement_change_bits':grid_change,'completed':True}),flush=True)


if __name__=='__main__':
    main()
