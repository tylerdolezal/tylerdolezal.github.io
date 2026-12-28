"""Plain SGC composition calibration using independently initialized replicas.

Coordinates, potential, active lattice size and temperature are fixed by the
sampler. This module tunes chemical potentials, not variance constraints or
phase stability. The local response is a covariance estimate, not a phase
diagnostic. Statistical convergence is conditional on the sampler's burn-in,
block length and independent replica construction.
"""
import copy
import math

import numpy as np

from .sampling_statistics import POLICY, MIN_ESS, MAX_RHAT, diagnose

KB_EV_K = 8.617333262145e-5


class InsufficientSampling(ValueError):
    """The sampler did not return enough independent blocks or replicas."""


def _number(x, name, lower=None, strict=False, upper=None):
    if type(x) not in (int,float):
        raise ValueError(f'{name} must be a finite number.')
    try:
        x=float(x)
    except OverflowError as exc:
        raise ValueError(f'{name} must be a finite number.') from exc
    if (not math.isfinite(x) or (lower is not None and (x<lower or (strict and x==lower))) or
            (upper is not None and x>upper)):
        raise ValueError(f'Invalid {name}.')
    return x


def _integer(x,name,lower=1):
    if type(x) is not int or x<lower:
        raise ValueError(f'{name} must be an integer ≥ {lower}.')
    return x


def _mapping(d, keys, name, positive=False):
    if not isinstance(d,dict) or set(d)!=set(keys):
        raise ValueError(f'{name} must contain exactly the string IDs for all active types.')
    return np.array([_number(d[t],f'{name}[{t}]',lower=0 if positive else None,strict=positive)
                     for t in keys],dtype=float)


def _config(config):
    if not isinstance(config,dict):
        raise ValueError('Calibration settings must be an object.')
    active=config.get('active_types')
    if not isinstance(active,(list,tuple)) or len(active)<2:
        raise ValueError('Calibration requires at least two active species.')
    active=tuple(_integer(t,'active type') for t in active)
    if len(set(active))!=len(active):
        raise ValueError('Active types must be unique.')
    ref=_integer(config.get('reference_type'),'reference type')
    if ref not in active:
        raise ValueError('Reference type must be active.')
    keys=tuple(str(t) for t in active)
    iref=active.index(ref)
    target=_mapping(config.get('target_fractions'),keys,'Target fractions',positive=True)
    if not np.all(target<1):
        raise ValueError('Positive target fractions must be less than one.')
    total=math.fsum(target)
    if abs(total-1)>1e-8:
        raise ValueError('Positive target fractions must sum to one.')
    target=target/total
    mu=_mapping(config.get('initial_delta_mu_eV',{t:0 for t in keys}),keys,'Initial relative chemical potentials')
    if mu[iref]!=0:
        raise ValueError('Reference relative chemical potential must be exactly zero.')
    if not math.isfinite(float(max(mu))-float(min(mu))):
        raise ValueError('Initial chemical potential differences must be finite.')
    T=_number(config.get('temperature_K'),'temperature_K',lower=1e-12)
    n=_integer(config.get('active_atom_count'),'active_atom_count')
    # The physical scale must be representable before accepting any samples.
    if not math.isfinite(_number(n,'active_atom_count')/(KB_EV_K*T)):
        raise ValueError('Active atom count and temperature yield an unrepresentable response scale.')
    return {
        'keys':keys,'active':active,'ref':ref,'iref':iref,'nonref':np.arange(len(active))!=iref,
        'target':target,'mu':mu,'T':T,'n':n,
        'tolerance':_number(config.get('composition_tolerance'),'composition_tolerance',lower=0,strict=True,upper=1),
        'iterations':_integer(config.get('max_iterations'),'max_iterations'),
        'max_step':_number(config.get('max_step_eV'),'max_step_eV',lower=0,strict=True),
        'block_samples':_integer(config.get('block_samples'),'block_samples'),
        'min_blocks':_integer(config.get('min_blocks'),'min_blocks',lower=4),
        'uncertainty_z':_number(config.get('uncertainty_z',2.0),'uncertainty_z',lower=0,strict=True),
        'required_confirmations':_integer(config.get('required_confirmations',2),'required_confirmations',lower=2),
        'regularization':_number(config.get('regularization',1e-3),'regularization',lower=0,strict=True,upper=1),
        'damping':_number(config.get('damping',.8),'damping',lower=0,strict=True,upper=1),
    }


def _as_array(samples,K):
    try:
        raw=np.asarray(samples)
        if raw.dtype.kind not in 'fiu':
            raise ValueError
        x=raw.astype(float,copy=False)
    except (ValueError,TypeError,OverflowError) as exc:
        raise ValueError('Sampler compositions must be a numeric 3D array.') from exc
    if x.ndim!=3 or x.shape[2]!=K:
        raise ValueError('Sampler shape must be (replicas, snapshots, active species).')
    if x.shape[0]<2:
        raise InsufficientSampling('At least two independently initialized replicas are required.')
    if x.shape[1]==0:
        raise InsufficientSampling('No post-burn-in composition snapshots were returned.')
    if not np.isfinite(x).all() or np.min(x)<-1e-10 or np.max(x)>1+1e-10:
        raise ValueError('Sampler returned nonfinite or invalid composition fractions.')
    if not np.allclose(x.sum(axis=2),1.0,atol=1e-8,rtol=0):
        raise ValueError('Every sampled composition must sum to one across active species.')
    return x


def _statistics(samples,s):
    x=_as_array(samples,len(s['active']))
    R,m,K=x.shape
    b=s['block_samples']
    B=m//b
    if B<2 or R*B<s['min_blocks']:
        raise InsufficientSampling(f'{R*B} full blocks available; need ≥ {s["min_blocks"]} total and ≥ 2 per replica.')
    # Use the same complete-block population for the estimates, block
    # uncertainty and replica uncertainty. Trailing partial blocks are dropped.
    used=B*b
    x=x[:,:used,:]
    mean=x.mean(axis=(0,1))
    # Block SEM assumes residual correlations beyond a full block are small.
    block_means=x.reshape(R,B,b,K).mean(axis=2).reshape(R*B,K)
    block_se=block_means.std(axis=0,ddof=1)/math.sqrt(R*B)
    # Replica SEM provides a separate check against persistent chain offsets.
    replica_means=x.mean(axis=1)
    replica_se=replica_means.std(axis=0,ddof=1)/math.sqrt(R)
    diagnostics=diagnose(x,s['keys'])
    reliable=all(v['reliable'] for v in diagnostics.values())
    # Missing correlated uncertainty is explicitly non-certifying. Keep the
    # finite legacy descriptive band for plotting, not as evidence of mixing.
    correlated_se=np.array([v['correlated_standard_error'] if v['correlated_standard_error'] is not None else 0. for v in diagnostics.values()])
    se=np.maximum(np.maximum(block_se,replica_se),correlated_se)
    err=mean-s['target']
    band=s['uncertainty_z']*se
    selected=x[:,:,s['nonref']]
    centered=selected-selected.mean(axis=1,keepdims=True)
    d=centered.reshape(R*used,K-1)
    covariance=(d.T@d)/(R*(used-1))
    flat_replicas=np.flatnonzero(np.all(np.ptp(x,axis=1)<=1e-14,axis=1))
    J=covariance*(s['n']/(KB_EV_K*s['T']))
    if not (np.isfinite(J).all() and np.isfinite(band).all()):
        raise ValueError('Composition response or uncertainty is not representable.')
    observed_min=x.min(axis=(0,1))
    observed_max=x.max(axis=(0,1))
    score=float(np.max(np.abs(err)+band))
    absent=observed_max<=1e-14
    flat=bool(len(flat_replicas))
    return {
        'mean':mean,'error':err,'block_se':block_se,'replica_se':replica_se,'se':se,'band':band,'J':J,
        'observed_min':observed_min,'observed_max':observed_max,'score':score,
        'replicas':R,'snapshots':m,'used':used,'blocks':R*B,'blocks_per_replica':B,
        'unobserved':absent,'no_fluctuations':flat,'flat_replicas':flat_replicas,
        'qualified':bool(reliable and score<=s['tolerance'] and not np.any(absent) and not flat),
        'sampling_diagnostics':diagnostics,'sampling_reliable':reliable,
    }


def _named(keys,values):
    return {k:float(v) for k,v in zip(keys,values)}


def _propose(s, stats, mu, trust):
    J=stats['J']
    eig,vec=np.linalg.eigh(J)
    lam_max=max(0.,float(eig[-1]))
    # When an active label was not seen at all, the corresponding measured
    # response carries no information. A log-ratio direction is only a bounded
    # exploratory move; its ideal mixing assumption is not treated as the model.
    absent=(stats['observed_max']<=1e-14)&(s['target']>0)
    flat=lam_max<=1e-12
    floor=s['regularization']*max(lam_max,1e-12)
    if flat or np.any(absent):
        floor_fraction=max(np.finfo(float).tiny,min(.01,.5/(s['n']*stats['replicas']*stats['used'])))
        explored_mean=np.maximum(stats['mean'],np.finfo(float).tiny)
        explored_mean[absent]=np.maximum(np.finfo(float).tiny,np.minimum(.5*s['target'][absent],floor_fraction))
        contrast=np.log(s['target'])-np.log(explored_mean)
        direction=KB_EV_K*s['T']*(contrast[s['nonref']]-contrast[s['iref']])
        method='exploratory_ideal_log_ratio'
    else:
        direction=vec@((vec.T@(-stats['error'][s['nonref']]))/(np.maximum(eig,0)+floor))
        method='coupled_covariance'
    direction*=s['damping']
    if not np.isfinite(direction).all():
        raise ValueError('Suggested change is not representable.')
    max_requested=float(np.max(np.abs(direction)))
    if max_requested>trust:
        direction*=trust/max_requested
    step=np.zeros(len(s['active']))
    step[s['nonref']]=direction
    next_mu=mu+step
    next_mu[s['iref']]=0.
    if not np.isfinite(next_mu).all() or not math.isfinite(float(max(next_mu))-float(min(next_mu))):
        raise ValueError('Suggested chemical potentials are not representable.')
    response={
        'method':method,'jacobian_units':'fraction/eV','min_eigenvalue':float(eig[0]),'max_eigenvalue':lam_max,
        'effective_rank':int(np.count_nonzero(eig>floor)),'regularization_floor':floor,
        'unobserved_types':[t for t,q in zip(s['active'],absent) if q],
        'trust_limit_eV':float(trust),'unclipped_step_norm_eV':max_requested,'step_eV':_named(s['keys'],step),
    }
    return next_mu,response


def binary_bracket(s, records, mu):
    """Use only independently measured, uncertainty-separated bounds from this run."""
    if len(s['active']) != 2:
        return None
    key = s['keys'][int(np.flatnonzero(s['nonref'])[0])]
    bounds = []
    for r in records:
        if r.get('status') != 'sampled':
            continue
        error = r['error_fractions'][key]
        band = r['uncertainty_half_width'][key]
        if not r.get('sampling_reliable') or r.get('no_measured_composition_fluctuations') or r.get('unobserved_types'):
            continue
        if error + band < 0:
            bounds.append((r['delta_mu_eV'][key], error, 'low'))
        elif error - band > 0:
            bounds.append((r['delta_mu_eV'][key], error, 'high'))
    lows = [b for b in bounds if b[2] == 'low']
    highs = [b for b in bounds if b[2] == 'high']
    if not lows or not highs:
        return None
    low, high = max(lows), min(highs)
    if low[0] >= high[0]:
        return None  # noisy/inconsistent response; do not assert a false bracket
    return low, high


def calibrate(config,sampler,on_iteration=None):
    """Tune relative μ at fixed T, then independently verify the measured target.

    sampler(delta_dict, iteration) returns equally spaced active fractions with
    shape (independent replicas >= 2, snapshots, active species). Iteration
    starts at 1. Every sampler call, including verification at identical μ,
    must initialize independent trajectories rather than reuse samples.
    on_iteration(record) is called once each attempt, including failures.
    """
    s=_config(config)
    if not callable(sampler) or (on_iteration is not None and not callable(on_iteration)):
        raise ValueError('A sampler and any iteration callback must be callable.')
    keys=s['keys']
    mu=s['mu'].copy()
    trust=s['max_step']
    min_trust=s['max_step']*1e-5
    records=[]
    best=None
    last_qualified_mu=None
    confirmations=0
    prior=None
    used_seeds=set()
    status='budget_exhausted'
    reason='Iteration budget ended before independent tolerance confirmation.'

    def publish(record):
        records.append(record)
        if on_iteration is not None:
            # Do not let observers mutate the optimizer's retained record.
            on_iteration(copy.deepcopy(record))

    for iteration in range(1,s['iterations']+1):
        record={'iteration':iteration,'delta_mu_eV':_named(keys,mu)}
        try:
            samples=sampler(dict(record['delta_mu_eV']),iteration)
            if isinstance(samples,dict) and samples.get('watchdog')=='runaway':
                direction=samples['direction']
                if len(keys)!=2 or direction not in (-1,1):
                    raise ValueError('Invalid binary watchdog result.')
                idx=int(np.flatnonzero(s['nonref'])[0])
                next_mu=mu.copy()
                next_mu[idx]-=direction*s['max_step']
                # Exploratory bounds are not equilibrium measurements.
                opposite=[q['delta_mu_eV'][keys[idx]] for q in records
                          if q.get('status')=='watchdog_rejected' and q.get('direction')==-direction]
                candidates=[v for v in opposite if (v-mu[idx])*direction<0]
                if candidates:
                    bound=min(candidates,key=lambda v:abs(v-mu[idx]))
                    next_mu[idx]=mu[idx]+float(np.clip((bound-mu[idx])/2,-s['max_step'],s['max_step']))
                record.update(status='watchdog_rejected',decision='watchdog_update',direction=direction,
                              watchdog=samples,next_delta_mu_eV=_named(keys,next_mu))
                confirmations=0
                last_qualified_mu=None
                prior=None
                trust=s['max_step']
                publish(record)
                if np.array_equal(next_mu,mu):
                    status,reason='stalled','Watchdog step is not representable.'
                    break
                mu=next_mu
                continue
            if isinstance(samples,dict):
                seeds=samples.get('replica_seeds')
                a=samples.get('samples')
                if not isinstance(seeds,list) or len(seeds)!=len(a) or any(type(v) is not int or v<0 for v in seeds) or len(set(seeds))!=len(seeds) or used_seeds.intersection(seeds):
                    raise ValueError('Sampling replica seed collision or missing provenance.')
                used_seeds.update(seeds)
                record.update(replica_seeds=seeds,sample_every_attempts=samples['sample_every_attempts'],sampling_folder=samples['sampling_folder'])
                samples=a
            stats=_statistics(samples,s)
        except InsufficientSampling as exc:
            status,reason='insufficient_sampling',str(exc)
            record.update(status=status,error=reason)
            publish(record)
            break
        except Exception as exc:
            status,reason='sampling_failed',str(exc) or type(exc).__name__
            record.update(status=status,error=reason)
            publish(record)
            break

        qualifies=stats['qualified']
        if qualifies:
            if last_qualified_mu is not None and np.array_equal(last_qualified_mu,mu):
                confirmations+=1
            else:
                confirmations=1
            last_qualified_mu=mu.copy()
        else:
            confirmations=0
            last_qualified_mu=None
        R,m,used=(stats[k] for k in ('replicas','snapshots','used'))
        record.update({
            'sampling_diagnostics':stats['sampling_diagnostics'],'sampling_reliable':stats['sampling_reliable'],
            'susceptibility_fraction_per_eV':{'types':[t for t in s['active'] if t!=s['ref']], 'matrix':stats['J'].tolist(), 'conditional':True, 'sampling_screen_pass':stats['sampling_reliable']},
            'status':'sampled','mean_fractions':_named(keys,stats['mean']),
            'error_fractions':_named(keys,stats['error']),
            'standard_error':_named(keys,stats['se']),
            'block_standard_error':_named(keys,stats['block_se']),
            'replica_standard_error':_named(keys,stats['replica_se']),
            'uncertainty_half_width':_named(keys,stats['band']),
            'observed_min_fractions':_named(keys,stats['observed_min']),
            'observed_max_fractions':_named(keys,stats['observed_max']),
            'max_error_with_uncertainty':stats['score'],'qualified':qualifies,
            'confirmation_count':confirmations,'independent_chains':R,'snapshots_per_chain':m,
            'unobserved_types':[t for t,q in zip(s['active'],stats['unobserved']) if q],
            'no_measured_composition_fluctuations':stats['no_fluctuations'],
            'flat_replica_indices':[int(i) for i in stats['flat_replicas']],
            'snapshots_used_per_chain':used,'total_blocks':stats['blocks'],'blocks_per_chain':stats['blocks_per_replica'],
        })
        if best is None or (not qualifies,not stats['sampling_reliable'],stats['score'])<(not best['qualified'],not best.get('sampling_reliable',False),best['max_error_with_uncertainty']):
            best=record
        if qualifies:
            if confirmations>=s['required_confirmations']:
                status='converged'
                reason='Correlated sampling and replica agreement screens passed, and composition with uncertainty fit tolerance on consecutive independent evaluations at the same chemical potentials.'
                record['decision']='confirmed'
                best=record
                publish(record)
                break
            record['decision']='confirm_same_mu'
            prior=None
            publish(record)
            continue
        # Never change a chemical potential based on a chain whose mixing
        # screen failed, or when uncertainty makes the target decision ambiguous.
        if not stats['sampling_reliable']:
            status,reason='insufficient_sampling','Composition mixing is unestablished: extend burn-in and production or investigate metastability and replica disagreement. No chemical-potential update inferred.'
            record.update(decision=status,error=reason)
            publish(record)
            break
        if not np.any(np.abs(stats['error'])>stats['band']):
            status,reason='insufficient_sampling','Target is statistically unresolved and the guarded tolerance is not met. Extend production at the same chemical potentials rather than infer an update.'
            record.update(decision=status,error=reason)
            publish(record)
            break
        if iteration==s['iterations']:
            record['decision']='budget_end'
            publish(record)
            break

        base_stats,base_mu,base_iteration=stats,mu,iteration
        decision='update'
        if prior is not None:
            old,old_mu,old_iteration=prior
            old_abs=float(np.max(np.abs(old['error'])))
            new_abs=float(np.max(np.abs(stats['error'])))
            margin=max(.1*s['tolerance'],float(np.max(old['band'])+np.max(stats['band'])))
            if new_abs>old_abs+margin:
                # Observed regression beyond error bars: retry from the prior
                # sampled candidate with a lower trust radius.
                trust=max(min_trust,trust*.5)
                base_stats,base_mu,base_iteration=old,old_mu,old_iteration
                decision='shrink_and_retry'
            elif stats['score']<.8*old['score']:
                trust=min(s['max_step'],trust*1.5)
        try:
            bracket=binary_bracket(s,records+[record],mu)
            if bracket is not None:
                low,high=bracket
                idx=int(np.flatnonzero(s['nonref'])[0])
                # Guard a secant interpolation away from both ends, and cap the
                # change relative to the currently sampled point.
                span=high[0]-low[0]
                fraction=float(np.clip(-low[1]/(high[1]-low[1]),.2,.8))
                candidate=low[0]+span*fraction
                next_mu=mu.copy()
                next_mu[idx]=mu[idx]+float(np.clip(candidate-mu[idx],-s['max_step'],s['max_step']))
                response={'method':'binary_bracket','lower_eV':low[0],'upper_eV':high[0],
                          'trust_limit_eV':s['max_step'],'step_eV':_named(keys,next_mu-mu)}
                decision='bracket_update'
                base_stats,base_mu,base_iteration=stats,mu,iteration
            else:
                next_mu,response=_propose(s,base_stats,base_mu,trust)
        except (ValueError,np.linalg.LinAlgError) as exc:
            status,reason='stalled',str(exc)
            record.update(decision='invalid_response',error=reason)
            publish(record)
            break
        record.update(decision=decision,response=response,response_from_iteration=base_iteration,
                      next_delta_mu_eV=_named(keys,next_mu))
        if np.array_equal(next_mu,mu):
            if stats['no_fluctuations'] or np.any(stats['unobserved']) or float(np.max(stats['band']))>s['tolerance']:
                status,reason='insufficient_sampling','Insufficient composition fluctuations, unobserved species, or excessive uncertainty with no indicated update.'
            else:
                status,reason='stalled','No representable chemical-potential update remains.'
            record.update(decision=status,error=reason)
            publish(record)
            break
        prior=(base_stats,base_mu.copy(),base_iteration)
        mu=next_mu
        publish(record)

    return {
        'schema':'simsforge.sgc-calibration.v1','status':status,'reason':reason,
        'active_types':list(s['active']),'reference_type':s['ref'],'active_atom_count':s['n'],'temperature_K':s['T'],
        'target_fractions':_named(keys,s['target']),'initial_delta_mu_eV':_named(keys,s['mu']),
        'delta_mu_eV':None if best is None else dict(best['delta_mu_eV']),
        'best_candidate':None if best is None else dict(best),
        'composition_tolerance':s['tolerance'],'uncertainty_z':s['uncertainty_z'],
        'required_confirmations':s['required_confirmations'],'max_iterations':s['iterations'],
        'max_step_eV':s['max_step'],'block_samples':s['block_samples'],'min_blocks':s['min_blocks'],
        'iterations':len(records),'records':records,
        'statistical_policy':POLICY,'min_effective_samples_per_chain':MIN_ESS,'max_rank_split_rhat':MAX_RHAT,
        'uncertainty_method':'Maximum of Geyer correlated MCSE of independent chain means, nonoverlapping block SEM, and independent-replica SEM, multiplied by uncertainty_z. Approximate diagnostic, not a guaranteed confidence interval.',
        'response_method':'Plain SGC: Within-replica pooled Cov(active fractions) × active_atom_count/(k_B T), restricted to nonreference types. Bounded regularized coupled updates; no variance constraint.',
    }
