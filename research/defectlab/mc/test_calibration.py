"""Numerical calibration tests independent of LAMMPS."""
import json
import unittest

import numpy as np

from mc.calibration import KB_EV_K, _config, _statistics, calibrate


def defaults(**kwargs):
    active=kwargs.get('active_types',[8,2,3,5])
    keys=list(map(str,active))
    return {
        'active_types':active,'reference_type':active[1],
        'target_fractions':{k:1/len(active) for k in keys},
        'initial_delta_mu_eV':dict.fromkeys(keys,0.),
        'temperature_K':820.,'active_atom_count':64,'composition_tolerance':.015,
        'max_iterations':13,'max_step_eV':.035,'block_samples':20,'min_blocks':40,
        **kwargs,
    }


def softmax(mu,T):
    logs=np.array(mu)/(KB_EV_K*T)
    weights=np.exp(logs-np.max(logs))
    return weights/weights.sum()


def oracle(config,reps=4,snapshots=807):
    keys=list(map(str,config['active_types']))
    def sample(mu,iteration):
        x=softmax([mu[t] for t in keys],config['temperature_K'])
        rng=np.random.default_rng(11391+iteration)
        return rng.multinomial(config['active_atom_count'],x,size=(reps,snapshots))/config['active_atom_count']
    return sample


class NumericalTests(unittest.TestCase):
    def test_coupled_multispecies_calibration_agrees_with_ideal_mixing(self):
        for species in [[8,2,3,5],[9,2,1,8,7,5,12,4,11]]:
            weights=np.arange(len(species),1,-1,dtype=float)
            weights=np.append(weights,2.)
            target=weights/weights.sum()
            config=defaults(active_types=species,composition_tolerance=.006,target_fractions={str(t):float(x) for t,x in zip(species,target)})
            trace=[]
            result=calibrate(config,oracle(config),trace.append)
            self.assertEqual(result['status'],'converged',result)
            self.assertEqual(result['records'],trace)
            self.assertEqual(result['records'][-1]['confirmation_count'],2)
            self.assertEqual(trace[-1]['delta_mu_eV'],trace[-2]['delta_mu_eV'])
            self.assertEqual(result['delta_mu_eV'][str(config['reference_type'])],0)
            self.assertIn('coupled_covariance',[r.get('response',{}).get('method') for r in trace])
            for i,t in enumerate(species):
                expected=KB_EV_K*config['temperature_K']*np.log(target[i]/target[1])
                self.assertAlmostEqual(result['delta_mu_eV'][str(t)],expected,delta=.006)
            for record in trace:
                if 'response' in record:
                    self.assertLessEqual(max(map(abs,record['response']['step_eV'].values())),config['max_step_eV']+1e-12)
            self.assertEqual(trace[-1]['snapshots_used_per_chain'],800)
            self.assertTrue(all(r['max_error_with_uncertainty']<=config['composition_tolerance'] for r in trace[-2:]))
            json.dumps(result,allow_nan=False)

    def test_within_replica_covariance_matches_ideal_jacobian_off_diagonals(self):
        config=defaults()
        mu={'8':.04,'2':0,'3':-.018,'5':.01}
        x=softmax(list(mu.values()),config['temperature_K'])
        j=_statistics(oracle(config,snapshots=8000)(mu,1),_config(config))['J']
        v=np.delete(x,1)
        expected=(np.diag(v)-np.outer(v,v))/(KB_EV_K*config['temperature_K'])
        np.testing.assert_allclose(j,expected,rtol=.045,atol=.01)
        self.assertTrue(np.all(j[np.triu_indices(len(v),1)]<0))

    def test_frozen_or_unobserved_species_do_not_certify(self):
        config=defaults(max_iterations=3)
        def frozen(mu,i):
            return np.broadcast_to([.25,.25,.25,.25],(2,400,4)).copy()
        r=calibrate(config,frozen)
        self.assertNotEqual(r['status'],'converged')
        self.assertTrue(r['records'][0]['no_measured_composition_fluctuations'])
        self.assertEqual(r['records'][0]['flat_replica_indices'],[0,1])

        def frozen_different(mu,i):
            x=np.empty((2,400,4))
            x[0,:,:]=[.5,.25,.125,.125]
            x[1,:,:]=[0,.25,.375,.375]
            return x
        stats=_statistics(frozen_different(None,0),_config(config))
        np.testing.assert_allclose(stats['J'],np.zeros((3,3)),atol=1e-13)
        self.assertFalse(stats['qualified'])

        config=defaults(target_fractions={'8':.334,'2':.332,'3':.333,'5':.001},max_iterations=2)
        def missing(mu,i):
            draws=np.random.default_rng(i+14).multinomial(64,[1/3,1/3,1/3,0.],size=(3,800))
            return draws/64
        r=calibrate(config,missing)
        self.assertEqual(r['status'],'insufficient_sampling')
        self.assertIn(5,r['records'][0]['unobserved_types'])
        self.assertFalse(r['records'][0]['sampling_reliable'])
        self.assertNotIn('next_delta_mu_eV',r['records'][0])
        self.assertFalse(r['records'][0]['qualified'])

    def test_one_independent_success_is_never_certified(self):
        config=defaults(max_iterations=1)
        r=calibrate(config,oracle(config))
        self.assertEqual(r['status'],'budget_exhausted')
        self.assertEqual(r['records'][0]['confirmation_count'],1)
        self.assertTrue(r['records'][0]['qualified'])
        self.assertIsNotNone(r['delta_mu_eV'])

    def test_best_evaluated_candidate_and_partial_records_survive_exception(self):
        config=defaults(target_fractions={'8':.6,'2':.2,'3':.1,'5':.1})
        ideal=oracle(config)
        def broken(mu,iteration):
            if iteration==2:
                raise RuntimeError('lost test replica')
            return ideal(mu,iteration)
        r=calibrate(config,broken)
        self.assertEqual(r['status'],'sampling_failed')
        self.assertEqual(r['records'][1]['error'],'lost test replica')
        self.assertEqual(r['delta_mu_eV'],r['records'][0]['delta_mu_eV'])
        self.assertNotEqual(r['delta_mu_eV'],r['records'][1]['delta_mu_eV'])

    def test_too_few_blocks_and_bad_sample_shape_are_not_valid_results(self):
        config=defaults()
        short=lambda mu,i: np.ones((2,39,4))*.25
        wrong=lambda mu,i: np.zeros((2,800,4))
        for fn,status in [(short,'insufficient_sampling'),(wrong,'sampling_failed')]:
            with self.subTest(status=status):
                r=calibrate(config,fn)
                self.assertEqual(r['status'],status)
                self.assertIsNone(r['best_candidate'])
                self.assertIsNone(r['delta_mu_eV'])

    def test_reject_bad_configuration(self):
        for override in [
            {'target_fractions':{'8':.4,'2':.4,'3':.2,'5':0}},
            {'target_fractions':{'8':.2,'2':.2,'3':.2,'5':.2}},
            {'initial_delta_mu_eV':{'8':0,'2':.2,'3':0,'5':0}},
            {'active_types':[8,2,8,5]},{'reference_type':11},{'active_atom_count':0},
            {'uncertainty_z':0},{'required_confirmations':1},
        ]:
            with self.subTest(override=override),self.assertRaises(ValueError):
                c=defaults(**override)
                calibrate(c,oracle(c))


if __name__=='__main__':
    unittest.main()

class CorrelatedTests(unittest.TestCase):
    def test_persistent_and_offset_chains_are_not_calibrated(self):
        config=defaults(active_types=[1,2],target_fractions={'1':.5,'2':.5})
        rng=np.random.default_rng(12)
        for x in [np.repeat(rng.binomial(64,.5,size=(4,10))/64,100,axis=1),
                  np.stack([rng.binomial(64,p,1000)/64 for p in [.4,.6,.4,.6]])]:
            a=np.stack([x,1-x],axis=2)
            r=calibrate(config,lambda mu,i:a)
            self.assertEqual(r['status'],'insufficient_sampling')
            self.assertFalse(r['records'][0]['sampling_reliable'])
            self.assertNotIn('next_delta_mu_eV',r['records'][0])
    def test_correlated_uncertainty_and_response(self):
        config=defaults(active_types=[1,2])
        rng=np.random.default_rng(9)
        x=np.repeat(rng.binomial(64,.5,size=(4,2000))/64,4,axis=1)
        a=np.stack([x,1-x],axis=2)
        r=_statistics(a,_config(config))
        for d in r['sampling_diagnostics'].values():
            self.assertTrue(d['reliable'])
            self.assertTrue(2.5<d['chains'][0]['g']<6)
            self.assertGreater(d['correlated_standard_error'],0)
        self.assertAlmostEqual(r['J'][0,0],.25/(KB_EV_K*config['temperature_K']),delta=.3)
        self.assertTrue(r['qualified'])
    def test_uncertain_target_stops_without_adjustment(self):
        config=defaults(active_types=[1,2],composition_tolerance=.00001)
        rng=np.random.default_rng(7)
        half=rng.binomial(64,.5,size=(2,1000))/64
        x=np.concatenate([half,1-half],axis=0)
        a=np.stack([x,1-x],axis=2)
        r=calibrate(config,lambda mu,i:a)
        self.assertEqual(r['status'],'insufficient_sampling')
        self.assertTrue(r['records'][0]['sampling_reliable'])
        self.assertNotIn('next_delta_mu_eV',r['records'][0])
