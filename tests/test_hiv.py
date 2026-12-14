"""
HIV scientific validation: CD4 decline, transmission ratios, ART effects,
VMMC, diagnosis timing, and natural history progression.

All HIV-specific biological/clinical validation lives here. Intervention
mechanics (coverage formats, stratification) live in test_hiv_interventions.py.
"""
import sys
from itertools import chain
import pytest

import numpy as np
import sciris as sc
import matplotlib.pyplot as plt

import starsim as ss
import stisim as sti
import hivsim

# The analyzers and testlib helpers live alongside this file
sys.path.append(str(sc.thisdir(__file__)))
import hiv_natural_history_analyzers as nha
from testlib import build_testing_sim


verbose = False
do_plot = False
sc.options(interactive=False)

# Standard population sizes, chosen so each test's assertions fail <5% of the time
# from stochastic noise while keeping runtimes small.
tiny_pop   = 10
small_pop  = 100
medium_pop = 1000
large_pop  = 4000


@sc.timer()
def test_cd4_counts_decline_untreated():
    sc.heading("Ensuring CD4 counts decline without treatment")

    # With no networks the only infections come from init_prev, so the default
    # 0.05 left a 5-agent sim with (usually) zero infections. Seed everyone
    # (init_prev=1.0) so all tiny_pop agents are infected and at least one is
    # guaranteed to show a CD4 decline over the run.
    analyzer = nha.CD4ByUIDTracker(subpop=nha.CD4ByUIDTracker.INFECTED)
    hiv = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=1.0)
    sim = build_testing_sim(analyzers=[analyzer], diseases=[hiv],
                            maternal_network=None, sexual_network=None,
                            pregnancy=None, death=None,
                            n_agents=tiny_pop, duration=5)
    sim.run()
    results = sim.results[analyzer.name][analyzer.result_name]

    assert len(results) > 0, f"Test requires at least one agent to have HIV, 0 found."

    found_decrease = False
    for uid, cd4_timeseries in results.items():
        # compute change in cd4 at all timesteps for the agent
        cd4_deltas = [cd4_timeseries[i+1] - cd4_timeseries[i] for i in range(len(cd4_timeseries)-1)]
        minimum_delta = min(cd4_deltas)

        # assert CD4 can never go back up (untreated)
        assert minimum_delta <= 0, f"CD4 erroneously went up for at least one untreated agent"
        if not found_decrease and minimum_delta < 0:
            found_decrease = True
    # ensure we have at least ONE agent with an actual decreasing CD4 (not just stable)
    assert found_decrease is True, f"CD4 is stable for all untreated agents, no decrease observed"
    return sim


@sc.timer()
def test_time_from_infection_to_aids_untreated():
    """Note: if a different definition of AIDS is represented in HIV module, update to use that."""
    sc.heading("Regression: Ensuring mean time from infection to AIDS (to falling state) is reasonable.")

    result_tolerance = 0.04  # fraction of the expected value: about 4 standard errors of the mean of the ~800 agents tracked
    # The infections at the start begin at it, and with no transmission or deaths, each reaches the falling stage
    # within 25 years, so their times are not cut short by the end of the run or selected by who survives
    hiv = sti.HIV(init_prev=0.2, beta_m2f=0, beta_m2c=0, beta_breastfeed=0, rel_death=0, dist_ti_init_infected=ss.constant(0))
    sim = build_testing_sim(analyzers=[nha.TimeToAIDSTracker()], diseases=[hiv], n_agents=large_pop, duration=25, pregnancy=None, death=None) # All ~800 infected reach AIDS
    sim.pars.rand_seed = 0
    sim.run()
    results = sim.results
    times_to_aids = list(chain(*results.timetoaidstracker['hiv.ti_to_aids']))

    # ensure we have at least ONE agent that progressed to AIDS before computing and checking mean
    assert len(times_to_aids) > 0, "Failed to generate at least one HIV infection for testing"

    mean_time = np.mean(times_to_aids)
    expected_mean = 121.7  # months: the mean of dur_acute (1.7 months) plus that of dur_latent (10 years)
    if verbose:
        print(f"{len(times_to_aids)} agents progressed to AIDS.")
        print(f"mean time to AIDS stage: {mean_time} timesteps.")
        print(f"expected_mean: {expected_mean} timesteps.")
        print(f"min time to AIDS stage: {min(times_to_aids)} timesteps.")
        print(f"max time to AIDS stage: {max(times_to_aids)} timesteps.")
    delta = result_tolerance * expected_mean
    msg = f"mean time to AIDS: {mean_time} not within delta: {delta} of expected: {expected_mean}"
    assert mean_time == pytest.approx(expected=expected_mean, rel=result_tolerance), msg
    return sim


@sc.timer()
def test_latent_transmission_ratio_is_1():
    sc.heading("Ensuring latent HIV transmission ratio is always 1.")

    sim = build_testing_sim(analyzers=[nha.RelativeInfectivityTracker(states=['latent'])], n_agents=small_pop, duration=1)
    sim.run()
    latent_ratios = sim.results['relativeinfectivitytracker']['hiv.latent_rel_trans']
    latent_ratios = list(set(chain(*latent_ratios)))

    assert len(latent_ratios) > 0, "Cannot test latent HIV transmission ratios, no latent transmission detected."
    assert len(latent_ratios) == 1, f"Multiple latent HIV transmission ratios detected (only 1 is valid): {latent_ratios}"
    assert latent_ratios[0] == 1, f"Only one latent HIV transmission ratio detected, but it is not 1: {latent_ratios}"
    return sim


@sc.timer()
def test_acute_transmission_higher_than_latent():
    sc.heading("Checking HIV transmission ratio acute > latent.")

    sim = build_testing_sim(analyzers=[nha.RelativeInfectivityTracker(states=['acute'])], n_agents=medium_pop, duration=3)
    sim.run()
    acute_ratios = sim.results['relativeinfectivitytracker']['hiv.acute_rel_trans']
    acute_ratios = list(set(chain(*acute_ratios)))

    assert len(acute_ratios) > 0, "Cannot test acute HIV transmission ratios, no acute transmission detected."
    minimum_ratio = min(acute_ratios)
    assert minimum_ratio > 1, f"Acute HIV transmission ratios must be greater than 1. Lowest detected value: {minimum_ratio}"
    return sim


@sc.timer()
def test_aids_transmission_is_higher_than_latent():
    sc.heading("Checking HIV transmission ratio AIDS > latent.")

    # 25 agents frequently produced no AIDS-stage transmission at all; small_pop
    # sustains the epidemic long enough for agents to progress to AIDS.
    sim = build_testing_sim(analyzers=[nha.RelativeInfectivityTracker(states=['aids'])], n_agents=3*small_pop, duration=4)
    sim.run()
    aids_ratios = sim.results['relativeinfectivitytracker']['hiv.aids_rel_trans']
    aids_ratios = list(set(chain(*aids_ratios)))

    assert len(aids_ratios) > 0, "Cannot test AIDS HIV transmission ratios, no AIDS transmission detected."
    minimum_ratio = min(aids_ratios)
    assert minimum_ratio > 1, f"AIDS HIV transmission ratios must always be > 1. Minimum detected value: {minimum_ratio}"
    return sim


@sc.timer()
def test_no_sexual_transmission_without_network():
    sc.heading("Ensuring no sexual transmission if there is no sexual network.")

    analyzer = nha.SexualTransmissionCountTracker()
    sim = build_testing_sim(analyzers=[analyzer], sexual_network=None, n_agents=small_pop, duration=1)
    sim.run()
    n_hiv_transmissions = sum(sim.results[analyzer.name][analyzer.result_name])

    assert n_hiv_transmissions == 0, f"Expected no sexual transmissions, but {n_hiv_transmissions} were detected."
    return sim


def _run_beta_test(baseline_m2f, baseline_m2c, mode: str, multiplier=2, result_tolerance=0.16,
                   n_agents=50000, duration=1, init_prev=0.2, fertility=10, rand_seed=1):
    if mode == 'sexual':
        analyzer = nha.SexualTransmissionCountTracker()
    elif mode == 'mtc':
        analyzer = nha.MTCTransmissionCountTracker()
    else:
        raise ValueError(f'Unknown beta test mode: {mode}')

    pregnancy = ss.Pregnancy(fertility_rate=fertility/1000)

    # Build baseline and test sims
    baseline_hiv = sti.HIV(beta_m2f=baseline_m2f, beta_m2c=baseline_m2c, init_prev=init_prev)
    sim_baseline = build_testing_sim(diseases=[baseline_hiv], pregnancy=pregnancy,
                            analyzers=[analyzer],
                            n_agents=n_agents, duration=duration)
    sim_baseline.pars['rand_seed'] = rand_seed
    sim_baseline.label = 'baseline'

    if mode == 'sexual':
        analyzer_test = nha.SexualTransmissionCountTracker()
    else:
        analyzer_test = nha.MTCTransmissionCountTracker()

    test_hiv = sti.HIV(beta_m2f=multiplier * baseline_m2f, beta_m2c=multiplier * baseline_m2c, init_prev=init_prev)
    sim_test = build_testing_sim(diseases=[test_hiv], pregnancy=ss.Pregnancy(fertility_rate=fertility/1000),
                            analyzers=[analyzer_test],
                            n_agents=n_agents, duration=duration)
    sim_test.pars['rand_seed'] = rand_seed
    sim_test.label = 'test'

    # Run in parallel
    msim = ss.parallel([sim_baseline, sim_test])
    sim_baseline, sim_test = msim.sims

    hiv_transmissions_baseline = sum(sim_baseline.results[analyzer.name][analyzer.result_name])
    assert hiv_transmissions_baseline > 0, f"Cannot assess effect of beta, no {mode} HIV transmissions occurred in baseline."

    hiv_transmissions_test = sum(sim_test.results[analyzer_test.name][analyzer_test.result_name])
    assert hiv_transmissions_test > 0, f"Cannot assess effect of beta, no {mode} HIV transmissions occurred in test."

    # check transmission ratio, expected to be approximately increased by "multiplier" if base beta is low enough
    expected_ratio = multiplier
    delta = result_tolerance * expected_ratio
    test_ratio = hiv_transmissions_test / hiv_transmissions_baseline

    if verbose:
        msg = f"{mode} transmission ratio: {test_ratio} ({hiv_transmissions_test}/{hiv_transmissions_baseline}) expected: {expected_ratio}"
        print(msg)

    msg = f"{mode} transmission ratio: {test_ratio} not within delta: {delta} of expected: {expected_ratio}"
    assert test_ratio == pytest.approx(expected=expected_ratio, rel=result_tolerance), msg



@sc.timer()
def test_doubling_hiv_maternal_beta_doubles_transmissions():
    sc.heading("Checking that doubling mtc beta roughly doubles mtc transmissions.")

    # High fertility + prevalence to generate enough births/transmissions with fewer agents
    _run_beta_test(baseline_m2f=0, baseline_m2c=0.0025, mode='mtc', multiplier=2, fertility=1000,
                   duration=5, n_agents=3*medium_pop, init_prev=1.0, result_tolerance=0.25) # About 110 vs 210 transmissions, a ratio of 1.7-2.1 over seeds


@sc.timer()
def test_mtct(do_plot=do_plot):
    """ Check prenatal and postnatal MTCT: both occur, results are consistent """
    sc.heading('Testing MTCT (prenatal + postnatal)...')

    # High fertility + high breastfeeding beta to ensure both transmission routes
    sim = hivsim.demo('simple', run=False, plot=False, n_agents=large_pop, dur=4, # At least 7 prenatal and 20 postnatal infections over seeds
                      beta_breastfeed=ss.permonth(0.1), init_prev=0.3)
    sim.run()

    total = sim.results.hiv.new_infections.sum()
    sex = sim.results.hiv.new_infections_sex.sum()
    mtct = sim.results.hiv.new_infections_mtct.sum()
    prenatal = sim.results.hiv.new_infections_prenatal.sum()
    postnatal = sim.results.hiv.new_infections_postnatal.sum()

    if verbose:
        print(f'Total: {total}, Sexual: {sex}, MTCT: {mtct} (prenatal: {prenatal}, postnatal: {postnatal})')

    # Both routes should produce infections
    assert prenatal > 0, f'Expected prenatal MTCT infections, got {prenatal}'
    assert postnatal > 0, f'Expected postnatal MTCT infections with BreastfeedingNet, got {postnatal}'

    # Consistency checks
    assert sex + mtct == total, f'Expected sex ({sex}) + mtct ({mtct}) == total ({total})'
    assert prenatal + postnatal == mtct, f'Expected prenatal ({prenatal}) + postnatal ({postnatal}) == mtct ({mtct})'

    if do_plot:
        fig, ax = plt.subplots()
        ax.plot(sim.t.yearvec, sim.results.hiv.new_infections_prenatal, label='Prenatal')
        ax.plot(sim.t.yearvec, sim.results.hiv.new_infections_postnatal, label='Postnatal')
        ax.set_ylabel('New MTCT infections')
        ax.set_xlabel('Year')
        ax.legend()
        ax.set_title('Prenatal vs postnatal MTCT')

    return sim


@sc.timer()
def test_pmtct():
    """
    Test PMTCT by varying one parameter at a time (6 sims: hi/lo for each of
    ANC testing, PMTCT efficacy, breastfeeding duration).
    """
    sc.heading('Testing PMTCT...')

    n_agents = 2000 # More agents for fewer years: at 500 for 10, breastfeeding gave as few as 2 vs 1 postnatal infections
    dur = 5
    def anc_eligibility(sim): # Undiagnosed women in the first trimester
        preg = sim.demographics.pregnancy
        return preg.P & (preg.P.time_in < ss.weeks(13)) & ~sim.diseases.hiv.diagnosed

    def make_sim(label, anc_prob=0, pmtct_eff=0.96, dur_bf=ss.years(0.75)):
        pregnancy = ss.Pregnancy(dur_breastfeed=dur_bf)
        intvs = [sti.HIVTest(), sti.ART(pmtct_efficacy=pmtct_eff), sti.VMMC(), sti.Prep()]
        if anc_prob > 0:
            intvs.insert(1, sti.HIVTest(
                test_prob_data=anc_prob, dt_scale=False, name='anc_test', eligibility=anc_eligibility,
            ))
        sim = hivsim.Sim(
            n_agents=n_agents, dur=dur, init_prev=0.3,
            demographics=[pregnancy, ss.Deaths()],
            interventions=intvs,
        )
        sim.label = label
        return sim

    # One pair per axis, holding others at defaults
    sims = [
        make_sim('anc_hi', anc_prob=0.9),
        make_sim('anc_lo', anc_prob=0.0),
        make_sim('eff_hi', pmtct_eff=0.96),
        make_sim('eff_lo', pmtct_eff=0.3),
        make_sim('bf_long', dur_bf=ss.years(2.0)),
        make_sim('bf_short', dur_bf=ss.years(0.25)),
    ]

    msim = ss.MultiSim(sims)
    msim.run()

    r = {sim.label: sc.objdict(
        mtct     = sim.results.hiv.new_infections_mtct.sum(),
        postnatal= sim.results.hiv.new_infections_postnatal.sum(),
        art_preg = sim.results.hiv.n_on_art_pregnant.sum(),
    ) for sim in msim.sims}

    if verbose:
        for name, vals in r.items():
            print(f'{name:10s}  mtct={vals.mtct:5.0f}  post={vals.postnatal:5.0f}  art_preg={vals.art_preg:5.0f}')

    assert r['anc_hi'].art_preg >= r['anc_lo'].art_preg, \
        f'High ANC should increase pregnant women on ART ({r["anc_hi"].art_preg:.0f} vs {r["anc_lo"].art_preg:.0f})'
    assert r['eff_hi'].mtct <= r['eff_lo'].mtct, \
        f'High PMTCT efficacy should reduce MTCT ({r["eff_hi"].mtct:.0f} vs {r["eff_lo"].mtct:.0f})'
    assert r['bf_long'].postnatal > r['bf_short'].postnatal, \
        f'Longer breastfeeding should increase postnatal MTCT ({r["bf_long"].postnatal:.0f} vs {r["bf_short"].postnatal:.0f})'

    return msim


@sc.timer()
def test_cd4_rises_on_ART():
    sc.heading("Ensuring that agent CD4 levels rise when on ART (monotonically in a short test)")

    # To keep test small, infect everyone with HIV and put everyone on ART immediately
    analyzer = nha.CD4ByUIDTracker(subpop=nha.CD4ByUIDTracker.ONART)
    test_intervention = sti.HIVTest(test_prob_data=1.0, dt_scale=False)  # everyone tests, first timestep
    initial_art_intervention = sti.ART(art_initiation=1.0)  # everyone diagnosed starts ART.

    duration = 1  # years
    hiv = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=1.0, dur_on_art=ss.constant(value=ss.years(duration)))
    sim = build_testing_sim(analyzers=[analyzer], diseases=[hiv],
                            death=None, maternal_network=None, sexual_network=None,
                            interventions=[test_intervention, initial_art_intervention],
                            n_agents=tiny_pop, duration=duration)
    sim.run()
    cd4_ts_by_uid = sim.results[analyzer.name][analyzer.result_name]

    # Ensure at least one agent timeseries was recorded
    assert len(cd4_ts_by_uid.keys()) > 0

    # assert that cd4 cound must go up monotonically while on ART (it eventually maxes out (delta=0) after a long time)
    for uid, cd4_ts in cd4_ts_by_uid.items():
        delta_cd4 = [cd4_ts[i+1] - cd4_ts[i] for i in range(len(cd4_ts)-1)]
        for delta in delta_cd4:
            assert delta > 0, f"Expected CD4 count on ART to go up, but instead changed by: {delta}"
    return sim


@sc.timer()
def test_art_increases_longevity():
    sc.heading("Ensuring that untreated HIV always kills and ART can prevent this (to some degree).")

    test_intervention = sti.HIVTest(test_prob_data=1, dt_scale=False)  # everyone tests first timestep
    initial_art_intervention = sti.ART(art_initiation=0.5)  # 50% of diagnosed agents uptake ART
    interventions = [test_intervention, initial_art_intervention]

    # infect everyone immediately
    # agents are on art for the full sim length
    #   ... and more (due to bug: https://github.com/starsimhub/stisim/issues/336)
    duration = 20  # years by default
    disease = sti.HIV(init_prev=1.0, dur_on_art=ss.constant(value=ss.years(duration*100)))

    sim = build_testing_sim(n_agents=tiny_pop, duration=duration, pregnancy=None, death=None,
                            interventions=interventions, diseases=[disease])
    sim.run()

    # at the end of the sim, assert that all agents are on ART (no non-ART agents alive)
    # at the end of the sim, assert that at least one person is alive
    hiv = sim.diseases.hiv
    n_alive = len(sim.people.alive.uids)
    n_alive_not_on_art = len((sim.people.alive & ~hiv.on_art).uids)

    if verbose:
        print(f"{n_alive} agents are alive, "
              f"{n_alive-n_alive_not_on_art} agents are alive and on ART, "
              f"{n_alive_not_on_art} are alive and NOT on ART.")

    assert n_alive > 0, f"Expected at least one agent to still be living, found none."
    assert n_alive_not_on_art == 0, f"Expected no agents to be still living without ART, there are {n_alive_not_on_art} ."

    return sim


@sc.timer()
def test_no_hiv_with_no_outbreaks():
    sc.heading("Ensuring that HIV infections remains zero without any seeding infections/events.")

    disease = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=0)
    sim = build_testing_sim(n_agents=medium_pop, duration=3, diseases=[disease])
    sim.run()

    # HIV infections should be 0 at all timesteps
    n_infected = sim.results.hiv.infected
    unique_values = list(set(n_infected))

    assert len(unique_values) == 1, f"Found {len(unique_values)} unique HIV infection counts, but there should only be one."
    assert unique_values[0] == 0, f"Found a single unique infection count: {unique_values[0]}, but it is not 0 as expected."

    return sim


@sc.timer()
def test_cd4_falls_after_ART_dropout():
    sc.heading("Ensuring that agent CD4 levels fall after discontinuing ART")

    # To keep test small, infect everyone with HIV and put everyone on ART immediately.
    # ART will be given to the agents for half of the simulation duration, after which all discontinue.
    analyzer = nha.CD4ByUIDTracker(subpop=nha.CD4ByUIDTracker.INFECTED)
    test_intervention = sti.HIVTest(test_prob_data=1.0, dt_scale=False)  # everyone tests, first timestep
    initial_art_intervention = sti.ART(art_initiation=1.0)  # everyone diagnosed starts ART.

    duration = 2  # years
    art_duration = ss.years(duration / 2)
    hiv = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=1.0, dur_on_art=ss.constant(value=art_duration))
    sim = build_testing_sim(analyzers=[analyzer], diseases=[hiv],
                            death=None, maternal_network=None, sexual_network=None,
                            interventions=[test_intervention, initial_art_intervention],
                            n_agents=tiny_pop, duration=duration)
    sim.run()
    cd4_ts_by_uid = sim.results[analyzer.name][analyzer.result_name]

    # Ensure at least one agent timeseries was recorded
    assert len(cd4_ts_by_uid.keys()) > 0

    # because cd4 counts are updated before interventions are applied (like going on/off art), this test will result in
    # the number of delta cd4_values "on ART" being one greater than the number of delta_cd4 values "off ART"
    n_dts_on_art = int(art_duration.value * 12)  # number of steps where agents are on ART, time indicies 0 through (nOn-1)
    for uid, cd4_ts in cd4_ts_by_uid.items():
        delta_cd4 = [cd4_ts[i+1] - cd4_ts[i] for i in range(len(cd4_ts)-1)]
        for i, delta in enumerate(delta_cd4):
            if i < n_dts_on_art:
                assert delta > 0, f"Expected CD4 count on ART to go up, but instead changed by: {delta}"
            else:
                assert delta < 0, f"Expected CD4 count off ART to go down, but instead changed by: {delta}"

    return sim


@sc.timer()
def test_rel_trans_rises_after_ART_dropout():
    sc.heading("Ensuring that agent rel_trans values rise after discontinuing ART (short test)")

    # To keep test small, infect everyone with HIV and put everyone on ART immediately.
    # ART will be given to the agents for half of the simulation duration, after which all discontinue.
    analyzer = nha.RelativeInfectivityByUIDTracker(subpop=nha.RelativeInfectivityByUIDTracker.INFECTED)
    test_intervention = sti.HIVTest(test_prob_data=1.0, dt_scale=False)  # everyone tests, first timestep
    initial_art_intervention = sti.ART(art_initiation=1.0)  # everyone diagnosed starts ART.

    duration = 1  # years
    art_duration = ss.years(duration / 2)
    hiv = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=1.0, dur_on_art=ss.constant(value=art_duration))
    sim = build_testing_sim(analyzers=[analyzer], diseases=[hiv],
                            death=None, maternal_network=None, sexual_network=None,
                            interventions=[test_intervention, initial_art_intervention],
                            n_agents=tiny_pop, duration=duration)
    sim.run()
    rel_trans_by_uid = sim.results[analyzer.name][analyzer.result_name]

    # Ensure at least one agent timeseries was recorded
    assert len(rel_trans_by_uid.keys()) > 0

    n_dts_on_art = int(art_duration.value * 12)  # number of steps where agents are on ART
    first_dt_off_art = n_dts_on_art # ART's effect follows its start and stop in the same step (see HIV.art_ramp())
    for uid, rel_trans_ts in rel_trans_by_uid.items():
        # in short-term ART, rel_trans will drop monotonically. Check delta_rel_trans during this time.
        delta_rel_trans = [rel_trans_ts[i+1] - rel_trans_ts[i] for i in range(n_dts_on_art - 1)]
        for i, delta in enumerate(delta_rel_trans):
            assert delta < 0, f"Expected rel_trans on ART to go down, but instead changed by: {delta}"

        # after ART is discontinued, rel_trans will pop back to 1.0 and remain unchanging. Check absolute values here.
        for rel_trans in rel_trans_ts[first_dt_off_art:]:
            assert rel_trans == 1.0, f"Expected rel_trans off ART to be 1.0, but instead is: {rel_trans}"

    return sim


@sc.timer()
def test_increased_testing_speeds_diagnosis():
    sc.heading("Ensuring that increased testing diagnoses agents more quickly (short test to prevent conflating HIV deaths)")

    base_prob = 0.05
    base_testing = sti.HIVTest(test_prob_data=base_prob, dt_scale=False)
    higher_prob = base_prob * 2
    higher_testing = sti.HIVTest(test_prob_data=higher_prob, dt_scale=False)

    n_agents = small_pop
    duration = 1  # years by default
    disease = sti.HIV(init_prev=1.0)

    sim1 = build_testing_sim(n_agents=n_agents, duration=duration,
                            diseases=[disease],
                            pregnancy=None, death=None,
                            sexual_network=None, maternal_network=None,
                            interventions=[base_testing])
    sim2 = build_testing_sim(n_agents=n_agents, duration=duration,
                            diseases=[disease],
                            pregnancy=None, death=None,
                            sexual_network=None, maternal_network=None,
                            interventions=[higher_testing])
    sims = [sim1, sim2]
    msim = ss.parallel(*sims)

    hiv = sim1.diseases.hiv
    n_diagnosed_base = hiv.results.diagnosed[-1]  # total diagnoses by end of simulation

    hiv = sim2.diseases.hiv
    n_diagnosed_higher = hiv.results.diagnosed[-1]  # total diagnoses by end of simulation

    if True:
        print(f"Testing rate: {base_prob}/dt n_diagnosed: {n_diagnosed_base} after {duration} year(s)\n"
              f"Testing rate: {higher_prob}/dt n_diagnosed: {n_diagnosed_higher} after {duration} year(s)\n")

    assert n_diagnosed_base > 0, "Expected at least one agent to be diagnosed, found none."
    assert n_diagnosed_higher > 0, "Expected at least one agent to be diagnosed, found none."
    assert n_diagnosed_higher > n_diagnosed_base, (f"Expected higher testing rates to diagnose agents faster, "
                                                   f"but went from {n_diagnosed_base} to {n_diagnosed_higher} diagnoses in {duration} year(s) instead.")

    return sims


@sc.timer()
def test_vmmc_reduces_male_infections():
    sc.heading("Ensuring that VMMC intervention reduces cumulative infections in males + eff_circ works properly.")

    n_agents = medium_pop
    duration = 1  # years

    # base, no VMMC comparison sim
    sim_baseline = build_testing_sim(n_agents=n_agents, duration=duration, pregnancy=None, death=None)

    # applying VMMC to all males
    vmmc = sti.VMMC(coverage=1.0)
    sim_vmmc = build_testing_sim(n_agents=n_agents, duration=duration, interventions=[vmmc], pregnancy=None, death=None)

    # applying more effective VMMC to all males (eff_circ lives on HIV, not VMMC)
    vmmc_eff = sti.VMMC(coverage=1.0)
    hiv_eff = sti.HIV(beta_m2f=0.05, beta_m2c=0.1, init_prev=0.05, eff_circ=0.8)
    sim_vmmc_eff = build_testing_sim(n_agents=n_agents, duration=duration, diseases=[hiv_eff],
                                      interventions=[vmmc_eff], pregnancy=None, death=None)

    sims = [sim_baseline, sim_vmmc, sim_vmmc_eff]
    msim = ss.parallel(*sims)

    baseline_inf = sum(sim_baseline.diseases.hiv.results.new_infections_m)
    vmmc_inf = sum(sim_vmmc.diseases.hiv.results.new_infections_m)
    vmmc_inf_eff = sum(sim_vmmc_eff.diseases.hiv.results.new_infections_m)

    if verbose:
        print(f"New male HIV infections, baseline: {baseline_inf} VMMC: {vmmc_inf}, VMMC+: {vmmc_inf_eff}")

    # ensuring test validity
    eff_circ = sim_vmmc.diseases.hiv.pars.eff_circ
    eff_circ_higher = sim_vmmc_eff.diseases.hiv.pars.eff_circ
    assert eff_circ_higher > eff_circ, f"Test setup failure, eff_circ_higher: {eff_circ_higher} should have a higher eff_circ than eff_circ: {eff_circ}"
    assert baseline_inf > 0, f"Expected male HIV infections in sim, found none."
    assert vmmc_inf     > 0, f"Expected male HIV infections in sim, found none."
    assert vmmc_inf_eff > 0, f"Expected male HIV infections in sim, found none."

    assert vmmc_inf     < baseline_inf, f"Expected VMMC to reduce male HIV infections, but it did not: baseline: {baseline_inf} VMMC: {vmmc_inf}"
    assert vmmc_inf_eff < vmmc_inf,     f"Expected VMMC+ to reduce male HIV infections, but it did not: VMMC: {vmmc_inf} VMMC+: {vmmc_inf_eff}"

    return sim_baseline, sim_vmmc, sim_vmmc_eff


@sc.timer()
def test_vmmc_is_male_only():
    sc.heading("Ensuring that VMMC intervention does not circumcise females.")

    vmmc = sti.VMMC(coverage=1.0)  # targeting all males
    sim = build_testing_sim(n_agents=tiny_pop, duration=1, interventions=[vmmc], pregnancy=None, death=None)
    sim.run()

    n_vmmc_female = len((sim.diseases.hiv.circumcised & sim.people.female).uids)
    assert n_vmmc_female == 0, f"Expected no females to be targeted by VMMC, but {n_vmmc_female} were"

    return sim


@sc.timer()
def test_vmmc_targeting():
    sc.heading("Ensuring that VMMC intervention targeting works properly.")

    min_age = 20
    max_age = 25
    duration = 1  # years

    # Target all males [20, 25) — eligibility is checked dynamically at each timestep,
    # so agents who turn 20 during the sim will also be circumcised
    vmmc_eligible = lambda sim: sim.people.male & (sim.people.age >= min_age) & (sim.people.age < max_age)
    vmmc = sti.VMMC(coverage=1.0, eligibility=vmmc_eligible)

    sim = build_testing_sim(n_agents=medium_pop, duration=duration, interventions=[vmmc], pregnancy=None, death=None)
    sim.run()

    people = sim.people
    circumcised = sim.diseases.hiv.circumcised
    # Agents eligible at any point during the sim had ages in [min_age, max_age) at some timestep,
    # so by the end their ages span [min_age, max_age + total aging). Over the run agents age
    # duration + one dt (Starsim applies an aging step each timestep, including the final one),
    # so an agent circumcised just under max_age can finish just above max_age + duration.
    max_aging = duration + sim.t.dt.years  # years of aging accrued over the whole sim
    correct_ages = (people.age >= min_age) & (people.age < (max_age + max_aging))

    n_incorrect_circ = len(( circumcised    & (~correct_ages)            ).uids)
    n_correct_circ =   len(( circumcised    & correct_ages    & people.male ).uids)
    n_missing_circ =   len(( (~circumcised) & correct_ages    & people.male ).uids)

    if verbose:
        print(f"Target males [20, 25) : correct circ: {n_correct_circ} mising circ: {n_missing_circ} n_incorrect circ: {n_incorrect_circ}")

    # Ensure circumcision occurred
    assert n_correct_circ > 0, f"Expected circumcisions to occur, but none did"

    # Ensure no out-of-range agents were circumcised
    assert n_incorrect_circ == 0, f"Expected no out-of-range aged agents to be circumcised, but {n_incorrect_circ} were."

    return sim


# Not currently implemented in hivsim, so leaving this partially-completed test commented out for future work
# def test_perinatally_infected_progress_faster(self):
#     sim = build_testing_sim(diseases=self.diseases, demographics=self.demographics,
#                             interventions=self.interventions, networks=self.networks,
#                             analyzers=[BirthTracker()],
#                             n_agents=500, duration=30)
#     sim.run()
#
#     peri_infected_uids = sim.results['birthtracker']['hiv.perinatally_infected_uids']
#     tis_acute = sim.results['birthtracker']['hiv.tis_acute']
#     tis_latent = sim.results['birthtracker']['hiv.tis_latent']
#     tis_falling = sim.results['birthtracker']['hiv.tis_falling']


@sc.timer()
def test_par_ranges(n_agents=medium_pop):
    """
    Test that HIV parameters affect dynamics in the expected direction.

    Each entry maps a parameter name to [lo, hi, result_key]. Higher parameter
    values should produce higher result values. For init_prev we compare at t=1
    (before dynamics wash it out); for everything else we compare at t=-1.
    """
    sc.heading('Test HIV parameter ranges')

    # [lo, hi, result_key, dur] — higher par values should produce higher result values
    par_effects = dict(
        beta_m2f              = [0.01,  0.2,  'cum_infections', 3], # About 4-10x more infections over seeds
        init_prev              = [0.01,  0.1,  'cum_infections', 1], # Compared at t=1, so a year is enough
        effective_art_efficacy = [0.96,  0.0,  'cum_deaths',     10], # Through extra infections, so it needs 10 years (at 5 it is often a tie); 0 rather than 0.5, whose few more deaths in 10 years (1 to 7 over seeds) are close to a tie
    )

    # Build all sims and run in one parallel call
    sims = []
    for par, (lo, hi, _, dur) in par_effects.items():
        sims.append(hivsim.Sim(n_agents=n_agents, dur=dur, verbose=0, label=f'{par}={lo}', **{par: lo}))
        sims.append(hivsim.Sim(n_agents=n_agents, dur=dur, verbose=0, label=f'{par}={hi}', **{par: hi}))

    ss.parallel(*sims)

    # Check results pairwise
    for i, (par, (lo, hi, result_key, _)) in enumerate(par_effects.items()):
        s0, s1 = sims[2*i], sims[2*i+1]
        ind = 1 if par == 'init_prev' else -1
        v0 = s0.results.hiv[result_key][ind]
        v1 = s1.results.hiv[result_key][ind]

        print(f'Checking {result_key:18s} with varying {par:15s} ... ', end='')
        assert v0 <= v1, f'Expected {result_key} to be lower with {par}={lo} than {hi}, but {v0} > {v1}'
        print(f'✓ ({v0:.1f} vs {v1:.1f})')

    return


@sc.timer()
def test_rel_sus_age(n_agents=6000):
    """
    Higher rel_sus_age multiplier for young women should produce more infections
    in that group relative to a sim with uniform susceptibility.
    """
    seeds = [1, 2] # Summed over seeds, since the effect on one is small (at 6,000 agents for 5 years, each of 18 seeds alone passed)
    rel_sus_age = [(15, 25, 'f', 3.0), (25, np.inf, 'f', 1.0)]
    make = lambda seed, **kw: sti.Sim(diseases=sti.HIV(init_prev=0.1, **kw), n_agents=n_agents, dur=5, rand_seed=seed, verbose=0) # The same init_prev in both, so only rel_sus_age differs
    sims_age = [make(seed, rel_sus_age=rel_sus_age) for seed in seeds]
    sims_uni = [make(seed) for seed in seeds]
    ss.parallel(sims_age + sims_uni)

    def young_female_infections(sim):
        ppl = sim.people
        ti_inf = sim.diseases.hiv.ti_infected.values
        return ((ppl.age.values >= 15) & (ppl.age.values < 25) & ppl.female.values & (ti_inf >= 0)).sum()

    yf_age = sum(young_female_infections(sim) for sim in sims_age)
    yf_uni = sum(young_female_infections(sim) for sim in sims_uni)
    assert yf_age > yf_uni, (
        f'rel_sus_age multiplier for young women should increase their infections; '
        f'age-dep={yf_age}, uniform={yf_uni}'
    )
    return sims_age, sims_uni


@sc.timer()
def test_prevalence_by_sex(n_agents=6000):
    """
    Under default parameters, female HIV prevalence should exceed male prevalence.

    This is a basic sanity check: biological susceptibility (rel_beta_f2m < 1 means
    women are more easily infected) and network structure should produce higher
    female prevalence. If this fails, something fundamental has changed.
    """
    sim = sti.Sim(diseases='hiv', n_agents=n_agents, dur=5, beta_m2f=0.05, init_prev=0.05) # At 3,000 agents for 10 years, a seed in six had higher male prevalence
    sim.run(verbose=0)

    prev_f = sim.results.hiv.prevalence_f[-1]
    prev_m = sim.results.hiv.prevalence_m[-1]

    print(f'Prevalence — F: {prev_f:.3f}, M: {prev_m:.3f}')
    assert prev_f > prev_m, f'Expected female prevalence ({prev_f:.3f}) > male ({prev_m:.3f})'
    return sim


@sc.timer()
def test_mtct_rates_in_range():
    """
    Verify default HIV parameters imply MTCT rates within published ranges.

    Published benchmarks:
    - Without ART: 15–45% cumulative MTCT (in utero + intrapartum + breastfeeding)
    - With full PMTCT / ART: < 5%

    Uses analytical calculation from beta values, not simulation, to avoid
    stochastic noise while still validating the parameterisation.
    """
    hiv = sti.HIV()
    beta_prenatal  = float(hiv.pars.beta_m2c)        # rate per month
    beta_postnatal = float(hiv.pars.beta_breastfeed)  # rate per month

    dur_preg_mo = 9   # standard gestation
    dur_bf_mo   = 9   # ss.Pregnancy default: lognorm mean=0.75 yr = 9 mo
    pmtct_eff   = 0.96  # sti.ART default pmtct_efficacy

    # Without intervention
    p_pre  = 1 - np.exp(-beta_prenatal  * dur_preg_mo)
    p_post = 1 - np.exp(-beta_postnatal * dur_bf_mo)
    p_no_art = 1 - (1 - p_pre) * (1 - p_post)

    assert 0.15 <= p_no_art <= 0.45, (
        f'Default params imply MTCT rate {p_no_art:.1%} — outside published range 15–45%'
    )

    # With full PMTCT (rel_sus reduced by pmtct_eff each timestep → effective rate scaled)
    p_pre_pmtct  = 1 - np.exp(-beta_prenatal  * (1 - pmtct_eff) * dur_preg_mo)
    p_post_pmtct = 1 - np.exp(-beta_postnatal * (1 - pmtct_eff) * dur_bf_mo)
    p_pmtct = 1 - (1 - p_pre_pmtct) * (1 - p_post_pmtct)

    assert p_pmtct < 0.05, (
        f'Full PMTCT MTCT rate {p_pmtct:.1%} — should be <5%'
    )

    return dict(p_no_art=p_no_art, p_pmtct=p_pmtct)


@sc.timer()
@pytest.mark.parametrize('on_art', [False, True])
def test_rel_death_scales_hiv_mortality(on_art, n_agents=6000):
    """rel_death scales HIV mortality monotonically, off- and on-ART alike."""
    sc.heading(f"Ensuring rel_death scales HIV deaths ({'on' if on_art else 'off'} ART)")

    def _deaths(rel_death=1.0, art_initiation=1.0, duration=15):
        test_intv = sti.HIVTest(test_prob_data=1, dt_scale=False)
        art = sti.ART(art_initiation=art_initiation)
        hiv = sti.HIV(init_prev=1.0, beta_m2f=0.0, rel_death=rel_death,
                      dur_on_art=ss.constant(value=ss.years(50)))
        sim = build_testing_sim(n_agents=n_agents, duration=duration,
                                pregnancy=None, death=None,
                                diseases=[hiv], interventions=[test_intv, art])
        sim.run()
        return int(sim.diseases.hiv.results.new_deaths.sum())

    if not on_art:
        # Off-ART: nobody initiates ART, so all deaths come from hiv_death (off_art_death_rate()).
        # 3 years, since by 15 nearly everyone has died whatever rel_death is; 3 gives about 760, 790, and 860 deaths
        d1 = _deaths(rel_death=0.5, art_initiation=0.0, duration=3)
        d2 = _deaths(rel_death=1.0, art_initiation=0.0, duration=3)
        d3 = _deaths(rel_death=2.0, art_initiation=0.0, duration=3)
        assert d1 < d2 < d3, (
            f'rel_death should scale off-ART HIV deaths monotonically; got {d1}, {d2}, {d3}'
        )
    else:
        # On-ART: everyone initiates ART immediately, so deaths come from art_death (on_art_death_rate()).
        # 4 years gives about 15-30, 35-60, and 75-105 deaths
        z1 = _deaths(rel_death=0.5, art_initiation=1.0, duration=4)
        z2 = _deaths(rel_death=1.0, art_initiation=1.0, duration=4)
        z3 = _deaths(rel_death=2.0, art_initiation=1.0, duration=4)
        assert z1 < z2 < z3, (
            f'rel_death should scale on-ART HIV deaths monotonically; got {z1}, {z2}, {z3}'
        )


def test_rel_death_f_applies_off_art_too(n_agents=3000):
    """ rel_death_f is folded into the shared off-ART baseline (off_art_death_rate()), so it
    should give women the same mortality benefit off ART as on ART -- not just on ART,
    which was the behavior prior to this fix. """
    sc.heading('Testing rel_death_f applies to off-ART mortality')

    captured = []
    orig = sti.HIV.off_art_death_rate
    def wrapped(self, uids):
        p = orig(self, uids)
        female = ~self.sim.people.male[uids]
        base = self.pars.cd4_death_rates[np.digitize(self.cd4[uids], self.pars.cd4_death_bins)] * self.pars.rel_death # The rate by CD4 count alone
        captured.append((sc.dcp(female), sc.dcp(p/base)))
        return p
    sti.HIV.off_art_death_rate = wrapped
    try:
        hiv = sti.HIV(init_prev=1.0, beta_m2f=0.0)
        art = sti.ART(art_initiation=0.0)  # nobody goes on ART -- isolates off-ART mortality
        sim = ss.Sim(diseases=hiv, networks=sti.StructuredSexual(), demographics=None,
                     interventions=[sti.HIVTest(test_prob_data=0.5), art],
                     n_agents=n_agents, start=2015, stop=2016, verbose=0)
        sim.run()
    finally:
        sti.HIV.off_art_death_rate = orig

    all_female = np.concatenate([f for f, p in captured])
    all_p = np.concatenate([p for f, p in captured])
    ratio = all_p[all_female].mean() / all_p[~all_female].mean() # The multiplier for women, at the same CD4 count
    expected = hiv.pars.rel_death_f
    assert abs(ratio - expected) < 1e-6, (
        f'Expected off-ART female:male mortality ratio ~= rel_death_f ({expected}), got {ratio:.3f}'
    )


def test_on_art_mortality_invariant_enforced():
    """ On-ART mortality is anchored to the off-ART CD4-based hazard so it can never
    exceed it, by construction -- but only if rel_art_mortality_effective/unsupp_m/f
    times the largest age/duration multiplier stays <= 1. This must be validated at
    init, since calibrating any of those pars past the threshold would otherwise
    silently invert the treatment effect with no error. """
    sc.heading('Testing on-ART mortality invariant is enforced at init')

    def _init(**kwargs):
        hiv = sti.HIV(**kwargs)
        sim = ss.Sim(diseases=hiv, networks=sti.StructuredSexual(), n_agents=tiny_pop,
                     start=2015, stop=2016, verbose=0)
        sim.init()

    _init()  # Default pars must pass

    # rel_art_mortality_unsupp_m=0.9 * art_death_age max (1.32) = 1.188 > 1
    with pytest.raises(ValueError):
        _init(rel_art_mortality_unsupp_m=0.9)

    # A too-large art_death_dur multiplier should also be caught
    with pytest.raises(ValueError):
        _init(art_death_dur=[(0, 1e9, 2.0)])


def test_art_efficacy_ramp_stays_in_bounds():
    """ Infectiousness of on-ART agents ramps from 1 down to (1 - full_eff) over
    time_to_art_efficacy; this must hold regardless of dt, not just at the
    default monthly resolution (time_to_art_efficacy is authored in months and
    must be converted to timesteps via dt, not used as a raw timestep count).

    Checks the multiplier of ART on rel_trans each time transmission reads it (via a class-level wrap of
    sti.ART.rel_trans_multiplier()), rather than via an end-of-timestep Analyzer: some of the agents that
    briefly go out of bounds are later excluded from on_art by ART's own coverage-matching logic within the
    same timestep, which would hide the violation from a same-timestep results/Analyzer snapshot despite it
    having been real and used for transmission that step. """
    sc.heading('Testing ART efficacy ramp stays within bounds at non-monthly dt')

    mins = []
    orig = sti.ART.rel_trans_multiplier
    def wrapped(self, sim):
        mult = orig(self, sim)
        art_uids = self.on_treatment.uids
        if len(art_uids):
            mins.append(mult[art_uids].min())
        return mult
    sti.ART.rel_trans_multiplier = wrapped
    try:
        hiv = sti.HIV(init_prev=0.5, dt=ss.weeks(1))
        sim = ss.Sim(diseases=hiv, networks=sti.StructuredSexual(),
                     interventions=[sti.HIVTest(test_prob_data=0.9), sti.ART(coverage=0.9)],
                     n_agents=small_pop, start=2015, stop=2016, verbose=0) # A year is twice the 6-month ramp
        sim.run()
    finally:
        sti.ART.rel_trans_multiplier = orig

    min_rel_trans = min(mins)
    art = sim.interventions.art
    min_possible = 1 - max(art.pars.effective_art_efficacy, art.pars.nonsupp_art_efficacy)
    assert min_rel_trans >= min_possible - 1e-9, (
        f'rel_trans for on-ART agents should never drop below 1-full_eff={min_possible}, '
        f'got min {min_rel_trans} over the run. A dt/unit mismatch in the efficacy ramp would let this go negative.'
    )


@sc.timer()
def test_transmission_on_other_networks():
    """ HIV transmits on a network between men and women that isn't one of hetero_networks, as on its own """
    sc.heading("Testing HIV transmission on another model's sexual network")

    class OtherNet(ss.SexualNet): # Named "othernet", which HIV's betas don't name
        pass

    def infections(net):
        sim = ss.Sim(diseases=sti.HIV(beta_m2f=0.2, init_prev=0.2), networks=net, n_agents=medium_pop,
                     start=2000, stop=2005, dt=ss.months(1), rand_seed=1, verbose=0)
        sim.run()
        return sim.results.hiv.new_infections_sex.sum()

    n_other = infections(OtherNet())
    n_own = infections(ss.SexualNet()) # Named "sexualnet", one of hetero_networks
    assert n_other > 0.5*n_own, f'Expected HIV to transmit on a network between men and women not in hetero_networks as on ss.SexualNet, not {n_other} vs {n_own} infections'
    return n_other


@sc.timer()
def test_init_prev_data_network():
    """ init_prev_data is read from the network given by init_prev_network """
    sc.heading("Testing init_prev_data on a network not called structuredsexual")
    import pandas as pd
    data = pd.DataFrame([dict(risk_group=rg, sex=sex, sw=sw, init_prev=0.5 if rg == 2 and not sw else 0)
                         for rg in range(3) for sex in ['female', 'male'] for sw in [0, 1]])
    sim = ss.Sim(diseases=sti.HIV(init_prev_data=data, init_prev_network='mynet'), networks=sti.StructuredSexual(name='mynet'),
                 n_agents=medium_pop, start=2000, stop=2001, dt=ss.months(1), verbose=0)
    sim.init()
    infected, net = sim.diseases.hiv.infected.uids, sim.networks.mynet
    assert len(infected), 'Expected infections from init_prev_data'
    assert (net.risk_group[infected] == 2).all(), 'Expected infections only in risk group 2, as in init_prev_data'
    return len(infected)


if __name__ == '__main__':
    do_plot = True
    sc.options(interactive=do_plot)
    timer = sc.timer()

    test_par_ranges()
    test_prevalence_by_sex()
    test_cd4_counts_decline_untreated()
    test_time_from_infection_to_aids_untreated()
    test_latent_transmission_ratio_is_1()
    test_acute_transmission_higher_than_latent()
    test_aids_transmission_is_higher_than_latent()
    test_no_sexual_transmission_without_network()
    test_transmission_on_other_networks()
    test_init_prev_data_network()
    test_doubling_hiv_maternal_beta_doubles_transmissions()
    test_mtct()
    test_pmtct()
    test_mtct_rates_in_range()
    test_cd4_rises_on_ART()
    test_art_increases_longevity()
    test_no_hiv_with_no_outbreaks()
    test_increased_testing_speeds_diagnosis()
    test_vmmc_reduces_male_infections()
    test_vmmc_is_male_only()
    test_vmmc_targeting()
    test_cd4_falls_after_ART_dropout()
    test_rel_trans_rises_after_ART_dropout()
    test_rel_sus_age()
    test_rel_death_scales_hiv_mortality(on_art=False)
    test_rel_death_scales_hiv_mortality(on_art=True)

    sc.heading("Total:")
    timer.toc()

    if do_plot:
        plt.show()
