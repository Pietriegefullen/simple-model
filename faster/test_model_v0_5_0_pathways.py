import unittest

import numpy as np

import system
from model_v0_5_0 import pathways


class ReactantAvailabilityTest(unittest.TestCase):
    def test_hydrolysis_stops_when_toc_is_unavailable_without_a_toc_km(self):
        hydrolysis = pathways.Hydrolysis({
            'Hydrolysis_v_max': 2.,
            'Hydrolysis_Kmb': 1.,
        })
        state = system.vector(0., 'M_Ferm', 1.)
        toc = system.index('TOC')
        doc = system.index('DOC')

        state[toc] = 1e-12
        self.assertAlmostEqual(hydrolysis.compute_v(0., state), 1.)
        np.testing.assert_allclose(hydrolysis(0., state)[[toc, doc]], [-1., 1.])

        for unavailable in (0., -1e-12):
            with self.subTest(toc=unavailable):
                state[toc] = unavailable
                self.assertEqual(hydrolysis.compute_v(0., state), 0.)
                np.testing.assert_array_equal(hydrolysis(0., state), 0.)

    def test_rate_series_checks_each_reactant_at_each_time(self):
        reaction = pathways.Pathway(
            pathways.Microbe('M_Fe3', v_max=2.),
            [pathways.Substance(1, 'Acetate', Km=1.), pathways.Substance(1, 'Fe3')],
            [pathways.Substance(1, 'Fe2')],
            use_thermodynamics=True,
        )
        states = np.ones((len(system.SYSTEM), 4))
        acetate = system.index('Acetate')
        iron = system.index('Fe3')
        states[acetate] = [1., 0., 1., 3.]
        states[iron, 2] = -1e-12
        states[system.index('Fe2')] = 0.
        time = np.arange(4.)

        with np.errstate(invalid='raise'):
            rates = reaction.compute_v(time, states)
            expected = [reaction.compute_v(t, state) for t, state in zip(time, states.T)]

        np.testing.assert_allclose(rates, expected)
        np.testing.assert_array_equal(rates[1:3], 0.)
        self.assertGreater(rates[0], 0.)
        self.assertGreater(rates[3], 0.)

    def test_all_unavailable_times_still_return_a_rate_per_time(self):
        hydrolysis = pathways.Hydrolysis({
            'Hydrolysis_v_max': 2.,
            'Hydrolysis_Kmb': 1.,
        })
        states = np.zeros((len(system.SYSTEM), 3))

        rates = hydrolysis.compute_v(np.arange(3.), states)

        self.assertEqual(rates.shape, (3,))
        np.testing.assert_array_equal(rates, np.zeros(3))
