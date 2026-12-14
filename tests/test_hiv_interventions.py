"""
Test HIV interventions: ART, VMMC, PrEP

Tests cover:
    - ART coverage input format equivalence (scalar, dict, DataFrame, stratified)
    - ART functional effects (people go on ART, warning without testing)
    - Scientific validation skeletons (mortality, parameter sensitivity, duration)
"""

import warnings
import pytest
import sciris as sc
import numpy as np
import pandas as pd
import starsim as ss
import stisim as sti
import hivsim
import matplotlib.pyplot as pl

n_agents = 1_000
do_plot  = False
sc.options(interactive=False)


# %% Coverage format tests
@sc.timer()
def test_art_specs(do_plot=do_plot):
    """ Check that scalar, dict, and DataFrame coverage all produce ART uptake """
    sc.heading('Testing ART coverage format equivalence...')

    years = np.arange(2000, 2021)
    p_vals = np.linspace(0, 0.9, len(years))

    specs = dict(
        scalar = sti.ART(coverage=0.5),
        dict_p = sti.ART(coverage={'year': [2000, 2020], 'value': [0, 0.9]}),
        df_p   = sti.ART(coverage=pd.DataFrame(index=years, data={'p_art': p_vals})),
        df_n   = sti.ART(coverage=pd.DataFrame(index=years, data={'n_art': p_vals * 1e6})),
    )

    sims = []
    for label, art in specs.items():
        sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
        sim.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), art]
        sim.label = label
        sims.append(sim)

    msim = ss.parallel(sims)

    results = dict()
    for sim in msim.sims:
        n_art = sim.results.hiv.on_art[-1]
        results[sim.label] = n_art
        assert n_art > 0, f'Expected people on ART with {sim.label} format, got {n_art}'

    if do_plot:
        fig, ax = pl.subplots()
        ax.bar(results.keys(), results.values())
        ax.set_ylabel('People on ART (final)')
        ax.set_title('ART coverage format comparison')

    return results


@sc.timer()
def test_art_mixed_coverage(do_plot=do_plot):
    """ Check that mixed n/p coverage format works (dual-column DF and dict with format list) """
    sc.heading('Testing mixed n/p coverage format...')

    # Dual-column DataFrame: n_art for early years, p_art for later
    years = np.arange(2000, 2021)
    df = pd.DataFrame(index=years)
    df['n_art'] = np.nan
    df['p_art'] = np.nan
    df.loc[2000:2010, 'n_art'] = np.linspace(0, 5000, 11)
    df.loc[2011:2020, 'p_art'] = np.linspace(0.5, 0.9, 10)

    art1 = sti.ART(coverage=df)
    sim1 = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
    sim1.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), art1]
    sim1.label = 'dual_column_df'

    # Dict with per-entry format list
    art2 = sti.ART(coverage={
        'year':   [2000, 2010, 2015, 2020],
        'value':  [0,    5000, 0.5,  0.9],
        'format': ['n',  'n',  'p',  'p'],
    })
    sim2 = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
    sim2.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), art2]
    sim2.label = 'mixed_format_dict'

    msim = ss.parallel([sim1, sim2])
    for sim in msim.sims:
        assert sim.results.hiv.on_art[-1] > 0, f'Expected people on ART with {sim.label}'

    return msim


@sc.timer()
def test_vmmc_specs(do_plot=do_plot):
    """ Check that scalar and dict VMMC coverage produce circumcisions """
    sc.heading('Testing VMMC coverage formats...')

    specs = dict(
        scalar = sti.VMMC(coverage=0.3),
        dict_p = sti.VMMC(coverage={'year': [2000, 2020], 'value': [0, 0.3]}),
        df_p   = sti.VMMC(coverage=pd.DataFrame(index=np.arange(2000, 2021), data={'p_vmmc': np.linspace(0, 0.3, 21)})),
    )

    sims = []
    for label, vmmc in specs.items():
        sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
        sim.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.1), vmmc]
        sim.label = label
        sims.append(sim)

    msim = ss.parallel(sims)

    results = dict()
    for sim in msim.sims:
        n_circ = sim.results.vmmc.n_circumcised[-1]
        results[sim.label] = n_circ
        assert n_circ > 0, f'Expected circumcisions with {sim.label} format, got {n_circ}'

    return results


@sc.timer()
def test_vmmc_hits_target(do_plot=do_plot):
    """ VMMC coverage is a prevalence (stock) target: the realized circumcision
    prevalence among males should converge to the target, NOT ratchet toward
    100%. Guards against the per-step-hazard regression where coverage was
    applied to the remaining-uncircumcised pool each step. """
    sc.heading('Testing VMMC converges to its coverage target...')

    target = 0.3
    sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=5) # A per-step hazard would push it near 1 within a year or two
    sim.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.1),
                              sti.VMMC(coverage=target)]
    sim.run()

    ppl = sim.people
    male_alive = ppl.male & ppl.alive
    prev = (male_alive & sim.diseases.hiv.circumcised).sum() / male_alive.sum()
    print(f'Realized male circumcision prevalence: {prev:.3f} (target {target})')
    assert 0.2 < prev < 0.45, (
        f'Expected circumcision prevalence near {target}, got {prev:.3f}. '
        'A value near 1.0 indicates the per-step-hazard overshoot regression.'
    )
    return prev


def test_prep_age_only_stratified_coverage():
    """ Age-only stratified coverage (no Gender column) must not implicitly restrict
    to males: Prep's default/typical eligibility (FSW, AGYW) is female, so an
    age-only stratum should enroll against whatever sex the eligibility pool
    already selects, not silently default to male like VMMC's age-only stratify. """
    sc.heading('Testing Prep age-only stratified coverage enrolls its (female) eligible pool...')

    cov_df = pd.DataFrame({
        'Year':   [2015, 2015],
        'AgeBin': ['[15,25)', '[25,100)'],
        'p_prep': [0.5, 0.3],
    })
    prep = sti.Prep(coverage=cov_df, name='prep')
    sim = sti.Sim(diseases='hiv', interventions=prep, n_agents=20_000, start=2015, stop=2018, verbose=0)
    sim.run()

    n_on_prep = np.array(sim.interventions.prep.results.n_on_prep)
    assert n_on_prep[-5:].sum() > 0, (
        f'Expected nonzero PrEP enrollment with age-only stratified coverage, got {n_on_prep}. '
        'A sex=1 (male) default for the missing Gender column would silently zero out '
        'Prep enrollment, since its eligible pool (FSW) is female.'
    )
    return sim


@sc.timer()
def test_art_stratified_coverage(do_plot=do_plot):
    """ Check that age/sex stratified coverage data is parsed and applied """
    sc.heading('Testing stratified ART coverage...')

    rows = []
    for year in [2005, 2015]:
        for gender in [0, 1]:
            for age_bin in ['[15,25)', '[25,35)', '[35,45)']:
                p = 0.3 if year == 2005 else 0.7
                p *= (1.2 if gender == 0 else 1.0)  # Higher for women (0=female)
                rows.append(dict(Year=year, Gender=gender, AgeBin=age_bin, NationalARTPrevalence=min(p, 1.0)))
    strat_df = pd.DataFrame(rows)

    sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
    sim.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), sti.ART(coverage=strat_df)]
    sim.run()
    assert sim.results.hiv.on_art[-1] > 0, 'Expected people on ART with stratified coverage (canonical names)'

    # Test with lowercase column names + Sex alias + string gender values
    rows_lc = []
    for year in [2005, 2015]:
        for sex in ['f', 'm']:
            for age_bin in ['[15,25)', '[25,35)', '[35,45)']:
                p = 0.4 if year == 2005 else 0.8
                rows_lc.append(dict(year=year, sex=sex, agebin=age_bin, coverage=min(p, 1.0)))

    sim2 = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
    sim2.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), sti.ART(coverage=pd.DataFrame(rows_lc))]
    sim2.run()
    assert sim2.results.hiv.on_art[-1] > 0, 'Expected people on ART with stratified coverage (string sex values)'

    return sim, sim2


def test_art_vls_coverage():
    """ Check vls_coverage: stratum defaults, value validation, and the p_effective_art guard """
    sc.heading('Testing ART vls_coverage...')

    # Stratified vls_coverage: a stratum missing from the data must default to 100% (not 0%)
    vls_df = pd.DataFrame({
        'Year':   [2020, 2020, 2020],
        'AgeBin': ['[15,25)', '[15,25)', '[25,100)'],
        'Gender': ['m', 'f', 'm'],
        'p_vls':  [0.5, 0.7, 0.75],
    })
    art = sti.ART(vls_coverage=vls_df, name='art')
    sim = sti.Sim(diseases='hiv', interventions=[sti.HIVTest(test_prob_data=0.3), art],
                  n_agents=n_agents, start=2015, stop=2016, verbose=0)
    sim.init()
    art = sim.interventions.art  # sti.Sim copies inputs; fetch the initialized instance
    missing_stratum = art.vls_coverage[('[25,100)', 0)]  # not present in vls_df
    assert np.all(missing_stratum == 1.0), f'Missing vls_coverage stratum should default to 1.0, got {missing_stratum}'

    # A proportion outside [0, 1] should raise, whether passed as a scalar...
    with pytest.raises(ValueError):
        bad_art = sti.ART(vls_coverage=70)
        sti.Sim(diseases='hiv', interventions=bad_art, n_agents=n_agents, start=2015, stop=2016, verbose=0).init()

    # ...or as a single-column DataFrame (format is inferred from the column name, not magnitude)
    with pytest.raises(ValueError):
        bad_df = pd.DataFrame({'p_vls': [75, 80]}, index=[2015, 2020])
        bad_art = sti.ART(vls_coverage=bad_df)
        sti.Sim(diseases='hiv', interventions=bad_art, n_agents=n_agents, start=2015, stop=2016, verbose=0).init()

    return sim


@sc.timer()
def test_art_vls_coverage_stock_tracks_over_time(do_plot=do_plot):
    """
    vls_coverage is a stock target: p_vls_given_art should track the current
    target, not the one that was active when each agent initiated ART.
    """
    sc.heading('Testing vls_coverage stock-target semantics over time...')

    def _build(vls_years, vls_vals):
        vls_df = pd.DataFrame({'Year': vls_years, 'p_vls': vls_vals})
        sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=3) # 3 years leaves the same gap as 20 (about 0.89 vs 0.29)
        sim.pars.interventions = [
            sti.HIVTest(name='hiv_test', test_prob_data=0.5),
            sti.ART(coverage=0.7, vls_coverage=vls_df),
        ]
        sim.pars.analyzers = [sti.art_coverage()]
        return sim

    # Ramp endpoints match the sim window (parse_coverage interpolates linearly).
    rising  = _build([2000, 2003], [0.3, 0.9])
    falling = _build([2000, 2003], [0.9, 0.3])
    msim = ss.parallel([rising, falling])

    r_ac = msim.sims[0].results.art_coverage
    f_ac = msim.sims[1].results.art_coverage
    final_rise = np.mean(r_ac.p_vls_given_art[-24:])
    final_fall = np.mean(f_ac.p_vls_given_art[-24:])

    assert final_rise > 0.75, f'Rising vls_coverage: final p_vls_given_art={final_rise:.2f}, expected >0.75'
    assert final_fall < 0.5,  f'Falling vls_coverage: final p_vls_given_art={final_fall:.2f}, expected <0.5'

    if do_plot:
        fig, ax = pl.subplots()
        ax.plot(msim.sims[0].t.yearvec, r_ac.p_vls_given_art, label='rising target')
        ax.plot(msim.sims[1].t.yearvec, f_ac.p_vls_given_art, label='falling target')
        ax.set_ylabel('p_vls_given_art')
        ax.legend()

    return msim


@sc.timer()
def test_art_vls_coverage_stratified_stock():
    """
    Stratified vls_coverage: an F/M target gap in the input must survive
    stock correction (a global ranking would collapse it toward the pool mean).
    """
    sc.heading('Testing stratified vls_coverage stock correction...')

    target_f, target_m = 0.85, 0.35
    age_bins = [15, 100]
    rows = [dict(Year=year, Gender=g, AgeBin='[15,100)', p_vls=p)
            for year in [2000, 2010]
            for g, p in [(0, target_f), (1, target_m)]]
    vls_df = pd.DataFrame(rows)

    sim = hivsim.demo('simple', run=False, plot=False, n_agents=10_000, dur=3) # About 550 on ART, so the gap (0.40-0.45 over seeds) isn't noise
    sim.pars.interventions = [
        sti.HIVTest(name='hiv_test', test_prob_data=0.5),
        sti.ART(coverage=0.7, vls_coverage=vls_df),
    ]
    sim.pars.analyzers = [sti.art_coverage(age_bins=age_bins)]
    sim.run()
    ac = sim.results.art_coverage

    final_f = np.mean(ac.p_vls_given_art_f[-24:])
    final_m = np.mean(ac.p_vls_given_art_m[-24:])
    assert final_f - final_m > 0.3, (
        f'F/M vls_coverage gap ({target_f}/{target_m}) collapsed: '
        f'F={final_f:.2f}, M={final_m:.2f}'
    )

    return sim


# %% Functional tests
@sc.timer()
def test_art_effects(do_plot=do_plot):
    """ Check that ART puts people on treatment with testing, and warns without """
    sc.heading('Testing ART functional effects...')

    # With testing → people on ART
    sim_with = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=2)
    sim_with.run()
    n_art = sim_with.results.hiv.on_art[-1]
    assert n_art > 0, f'Expected people on ART with the default demo, got {n_art}'

    # Without testing → warning raised and no-one on ART
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        sim_without = sti.Sim(
            diseases=sti.HIV(beta_m2f=0.05, init_prev=0.05),
            networks=sti.StructuredSexual(),
            demographics=[ss.Pregnancy(fertility_rate=0.01), ss.Deaths(death_rate=0.01)],
            interventions=[sti.ART(coverage=0.9)],
            n_agents=n_agents, dur=2, verbose=0,
        )
        sim_without.run()
        warn_texts = [str(x.message) for x in w]
        has_testing_warn = any('testing' in t.lower() for t in warn_texts)

    assert has_testing_warn, 'Expected a warning about missing HIV testing intervention'
    n_art_no_test = sim_without.results.hiv.on_art[-1]
    assert n_art_no_test == 0, f'Expected no-one on ART without testing, got {n_art_no_test}'

    if do_plot:
        fig, axes = pl.subplots(1, 2, figsize=(12, 5))
        axes[0].plot(sim_with.t.yearvec, sim_with.results.hiv.on_art)
        axes[0].set_title('With testing')
        axes[0].set_ylabel('People on ART')
        axes[1].plot(sim_without.t.yearvec, sim_without.results.hiv.on_art)
        axes[1].set_title('Without testing')

    return sim_with, sim_without


@sc.timer()
def test_art_no_pregnancy(do_plot=do_plot):
    """ Check that ART works when pregnancy is not in the sim (issue #313) """
    sc.heading('Testing ART without pregnancy module...')

    sim = sti.Sim(
        diseases=sti.HIV(beta_m2f=0.05, init_prev=0.05),
        networks=sti.StructuredSexual(),
        demographics=[ss.Deaths(death_rate=0.01)],
        interventions=[
            sti.HIVTest(name='hiv_test', test_prob_data=0.3),
            sti.ART(coverage=0.8),
        ],
        n_agents=n_agents, dur=3, verbose=0,
    )
    sim.run()
    assert sim.results.hiv.on_art[-1] > 0, 'Expected people on ART without pregnancy module'

    return sim


@sc.timer()
def test_art_pmtct_without_pregnancy():
    """ ART's PMTCT protects children on maternal networks made without ss.Pregnancy """
    sc.heading('Testing PMTCT without ss.Pregnancy...')

    class Prenatal(ss.PrenatalNet):
        """ Edges from each woman on ART to someone susceptible, each step, with no ss.Pregnancy """
        def init_pre(self, sim):
            ss.Network.init_pre(self, sim)
            return

        def step(self):
            if len(self):
                self.remove_edges(np.ones(len(self), bool))
            hiv, ppl = self.sim.diseases.hiv, self.sim.people
            mothers = (hiv.on_art & ppl.female & ppl.alive).uids
            children = (hiv.susceptible & ppl.alive).uids[:len(mothers)]
            self.append(p1=mothers[:len(children)], p2=children)
            return

    def mtct(pmtct_efficacy):
        sim = ss.Sim(
            diseases=sti.HIV(init_prev=0.3, beta_m2f=0, beta_m2c=0.5, init_diagnosed=ss.bernoulli(p=1)),
            networks=Prenatal(name='prenatalnet'),
            interventions=sti.ART(pmtct_efficacy=pmtct_efficacy, effective_art_efficacy=0, nonsupp_art_efficacy=0, dur_on_art=ss.constant(ss.years(10))),
            n_agents=n_agents, start=2000, stop=2001, dt=ss.months(1), verbose=0,
        )
        sim.run()
        assert sim.results.hiv.on_art[1] > 0
        return sim.results.hiv.new_infections_prenatal.sum()

    n_none, n_full = mtct(0), mtct(1)
    assert n_none > 0, 'Expected transmission from mothers on ART without PMTCT'
    assert n_full == 0, f'Expected no transmission from mothers on ART with full PMTCT, not {n_full}'
    return n_none, n_full


@sc.timer()
def test_art_no_testing_warning_with_other_testing():
    """ No warning about a missing HIV test when another module refers people to ART """
    sc.heading('Testing the missing-test warning with testing done by another module...')

    class OtherTesting(ss.Intervention):
        def step(self):
            hiv = self.sim.diseases.hiv
            new = (hiv.infected & ~hiv.diagnosed).uids
            hiv.diagnosed[new] = True
            hiv.refer(new)
            return

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        sim = sti.Sim(
            diseases=sti.HIV(beta_m2f=0.05, init_prev=0.05),
            networks=sti.StructuredSexual(),
            demographics=[ss.Deaths(death_rate=0.01)],
            interventions=[OtherTesting(), sti.ART()],
            n_agents=n_agents, dur=2, verbose=0,
        )
        sim.run()
    assert sim.results.hiv.on_art[-1] > 0, 'Expected people on ART'
    warned = [str(x.message) for x in w if 'testing intervention' in str(x.message)]
    assert not warned, f'Expected no warning about a missing HIV test, got {warned}'
    return sim


# %% Coverage matching tests
@sc.timer()
def test_art_coverage_matching(do_plot=do_plot):
    """ Check that ART intervention matches supplied coverage data """
    sc.heading('Testing ART coverage matching...')

    # Simple constant proportion coverage
    target_p = 0.7
    sim = hivsim.demo('simple', run=False, plot=False, n_agents=1_000, dur=3)
    sim.pars.interventions = [
        sti.HIVTest(name='hiv_test', test_prob_data=0.5),
        sti.ART(coverage=target_p),
    ]
    sim.pars.analyzers = [sti.art_coverage()]
    sim.run()

    ac = sim.results.art_coverage
    # Check coverage in the last few years (after ramp-up)
    rtol = 0.3  # Generous tolerance for stochastic model with 1K agents
    final_p = np.mean(ac.p_art[-24:])  # Last 2 years of monthly data
    assert np.isclose(final_p, target_p, rtol=rtol), \
        f'Expected ART coverage ~{target_p}, got {final_p:.2f} (rtol={rtol})'

    if do_plot:
        fig, axes = pl.subplots(1, 2, figsize=(12, 5))
        axes[0].plot(sim.t.yearvec, ac.n_art, label='On ART')
        axes[0].set_ylabel('Count')
        axes[0].set_title('ART numbers')
        axes[1].plot(sim.t.yearvec, ac.p_art, label='Coverage')
        axes[1].axhline(target_p, color='k', ls='--', label=f'Target ({target_p})')
        axes[1].set_ylabel('Proportion')
        axes[1].set_title('ART coverage')
        axes[1].legend()

    return sim


@sc.timer()
def test_art_stratified_coverage_matching(do_plot=do_plot):
    """ Check that age-stratified ART coverage approximately matches supplied targets """
    sc.heading('Testing stratified ART coverage matching...')

    # Build stratified coverage data: higher coverage for older age groups and women.
    # 4 strata (2 age bins × 2 sexes) keeps enough infected agents per stratum at
    # n_agents=3k for the per-stratum assertion to be meaningful (at 1k, the infected
    # men 15-30 were 1 to 6 agents, so a seed could fail on Starsim 3 and 4 alike).
    age_bins = [15, 30, 100]
    targets = {}
    rows = []
    # Use constant coverage across the sim window (start=2000, dur=5) — this avoids
    # ramp-up artefacts and lets the assertion compare the final state directly to
    # the target. Both years carry the same per-stratum target.
    for year in [2000, 2005]:
        for gender in [0, 1]:
            for lo, hi in zip(age_bins[:-1], age_bins[1:]):
                ab = f'[{lo},{hi})'
                age_factor = 1 + (lo - 15) * 0.01  # Slightly higher for older
                sex_factor = 1.1 if gender == 0 else 1.0  # Higher for women (0=female)
                p = min(0.7 * age_factor * sex_factor, 0.95)
                rows.append(dict(Year=year, Gender=gender, AgeBin=ab, coverage=p))
                if year == 2005:
                    targets[(ab, gender)] = p

    strat_df = pd.DataFrame(rows)
    sim = hivsim.demo('simple', run=False, plot=False, n_agents=3_000, dur=5)
    sim.pars.interventions = [
        sti.HIVTest(name='hiv_test', test_prob_data=0.5),
        sti.ART(coverage=strat_df),
    ]
    sim.pars.analyzers = [sti.art_coverage(age_bins=age_bins)]
    sim.run()

    ac = sim.results.art_coverage

    # Check aggregate coverage is nonzero (stratified data also produces a meaningful total)
    final_p = np.mean(ac.p_art[-24:])
    assert final_p > 0.1, f'Expected meaningful aggregate ART coverage with stratified data, got {final_p:.2f}'

    # Per-stratum coverage should approximately match the supplied targets — this is the
    # whole point of stratified input. Tolerance is generous to allow for finite-population
    # noise (3k agents split across 4 strata) and for diagnosis lag (newly-eligible agents
    # must first be diagnosed by HIVTest before ART can initiate them).
    tol = 0.20
    for (ab, gender), target_p in targets.items():
        lo, hi = sti.parse_age_range(ab)
        sex = 'f' if gender == 0 else 'm'
        key = f'p_art_{sex}_{int(lo)}_{int(hi)}'
        measured_p = np.mean(ac[key][-24:])
        print(f'  {key}: target={target_p:.2f}, measured={measured_p:.2f}')
        assert abs(measured_p - target_p) < tol, (
            f'Stratum {key}: measured {measured_p:.2f} vs target {target_p:.2f} '
            f'(tol {tol}). Stratified ART correction is not preserving per-stratum targets.'
        )

    if do_plot:
        fig, axes = pl.subplots(1, 2, figsize=(14, 5))
        for sex, ax in [('f', axes[0]), ('m', axes[1])]:
            for i in range(len(age_bins) - 1):
                lo, hi = age_bins[i], age_bins[i + 1]
                key = f'p_art_{sex}_{lo}_{hi}'
                ax.plot(sim.t.yearvec, ac[key], label=f'{lo}-{hi}')
            ax.set_ylabel('ART coverage')
            ax.set_title(f'{"Women" if sex == "f" else "Men"}')
            ax.legend()
            ax.set_ylim(0, 1)

    return sim


# %% Scientific validation skeletons
@sc.timer()
def test_art_reduces_mortality(do_plot=do_plot):
    """ Check that HIV mortality is lower with ART than without """
    sc.heading('Testing ART reduces mortality...')

    # Without ART
    sim_no_art = hivsim.demo('simple', run=False, plot=False, n_agents=1_000, dur=2) # Short, since the assertion below is not yet on
    sim_no_art.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3)]
    sim_no_art.label = 'no_art'

    # With ART
    sim_art = hivsim.demo('simple', run=False, plot=False, n_agents=1_000, dur=2)
    sim_art.pars.interventions = [
        sti.HIVTest(name='hiv_test', test_prob_data=0.3),
        sti.ART(coverage=0.8),
    ]
    sim_art.label = 'with_art'

    msim = ss.parallel([sim_no_art, sim_art])
    sim_no_art, sim_art = msim.sims

    deaths_no_art = sim_no_art.results.hiv.new_deaths.sum()
    deaths_art    = sim_art.results.hiv.new_deaths.sum()

    if do_plot:
        fig, ax = pl.subplots()
        ax.plot(sim_no_art.t.yearvec, np.cumsum(sim_no_art.results.hiv.new_deaths), label='No ART')
        ax.plot(sim_art.t.yearvec, np.cumsum(sim_art.results.hiv.new_deaths), label='With ART')
        ax.legend()
        ax.set_ylabel('Cumulative HIV deaths')
        ax.set_title('ART mortality reduction')

    # TODO: uncomment once parameterized and validated with sufficient population
    # assert deaths_art < deaths_no_art, f'Expected fewer deaths with ART ({deaths_art}) than without ({deaths_no_art})'

    return sim_no_art, sim_art


@sc.timer()
def test_art_parameter_sensitivity(do_plot=do_plot):
    """ Check that ART coverage and initiation parameters affect outcomes as expected """
    sc.heading('Testing ART parameter sensitivity...')

    par_effects = dict(
        coverage       = [0.2, 0.9],
        art_initiation = [0.3, 0.95],
    )

    results = dict()
    sims = []
    for par, (lo, hi) in par_effects.items():
        for val in [lo, hi]:
            if par == 'coverage':
                art = sti.ART(coverage=val)
            else:
                # No coverage cap — art_initiation is the only constraint, giving
                # a clear signal: higher p → faster uptake → more on ART at end.
                art = sti.ART(art_initiation=ss.bernoulli(p=val))
            sim = hivsim.demo('simple', run=False, plot=False, n_agents=n_agents, dur=3, rand_seed=0) # 3 years leaves a gap of 2-4x over seeds
            sim.pars.interventions = [sti.HIVTest(name='hiv_test', test_prob_data=0.3), art]
            sim.label = (par, val)
            sims.append(sim)
    
    msim = ss.parallel(sims)

    for sim in msim.sims:
        n_on_art = sim.results.hiv.on_art[-1]
        results[sim.label] = n_on_art

    for par, (lo, hi) in par_effects.items():
        v_lo = results[(par, lo)]
        v_hi = results[(par, hi)]
        assert v_lo <= v_hi, f'Expected higher {par} to increase ART uptake, but {par}={lo} gave {v_lo} vs {par}={hi} gave {v_hi}'

    return results


@sc.timer()
def test_art_duration(do_plot=do_plot):
    """ Check that agents remain on ART for expected durations """
    sc.heading('Testing ART duration tracking...')

    # Set a known constant ART duration and create a mini sim
    dur_years = 5
    run_years = dur_years - 1
    sim_kwargs = dict(n_agents=10, dur=run_years, start=1990, verbose=0)

    # HIV parameters: everyone starts infected and with a fixed duration on ART
    hiv_pars = dict(init_prev=1.0, dur_on_art=ss.constant(value=ss.years(dur_years)))

    # Interventions: 100% testing and ART initiation to ensure everyone starts ART at ti~0
    interventions=[
        sti.HIVTest(test_prob_data=1.0, dt_scale=False),
        sti.ART(art_initiation=1.0),
    ]

    # Make the sim
    sim = hivsim.demo(
        'simple', plot=False,
        demographics=[ss.Deaths(death_rate=0)],  # No deaths to isolate ART duration effect
        interventions=interventions,
        **hiv_pars,
        **sim_kwargs,
    )

    # All agents should still be on ART — the sim is shorter than dur_on_art
    hiv = sim.diseases.hiv
    n_alive  = len(sim.people.alive.uids)
    n_on_art = len(hiv.on_art.uids)
    assert n_on_art == n_alive, f'Expected all {n_alive} living agents on ART, got {n_on_art}'

    # Everyone started ART at ti~0, so mean duration should approximate run_years
    on_art = hiv.on_art.uids
    ti_start = hiv.ti_art[on_art]
    durations_years = (sim.t.ti - ti_start) * sim.pars.dt.years
    mean_dur = float(np.nanmean(durations_years))
    assert np.isclose(mean_dur, run_years, atol=0.5), f'Expected mean ART duration ~{run_years} years, got {mean_dur:.1f}'

    if do_plot:
        fig, ax = pl.subplots()
        ax.hist(durations_years[~np.isnan(durations_years)], bins=20)
        ax.set_xlabel('Years on ART')
        ax.set_ylabel('Count')
        ax.set_title(f'ART duration distribution (mean={mean_dur:.1f} years)')

    return sim


@sc.timer()
def test_art_dx2tx_delay(do_plot=do_plot):
    """ Check dur_dx2tx on HIVTest enforces a delay between diagnosis and ART start """
    sc.heading('Testing dur_dx2tx (diagnosis → treatment) delay...')

    # Build two sims that only differ in the dx→tx delay
    delay_years = 2
    sim_kwargs = dict(n_agents=200, dur=delay_years + 2, start=1990, verbose=0)
    hiv_pars = dict(init_prev=1.0, dur_on_art=ss.constant(value=ss.years(10)))

    def make_sim(delay):
        return hivsim.demo(
            'simple', plot=False,
            demographics=[ss.Deaths(death_rate=0)],
            interventions=[
                sti.HIVTest(test_prob_data=1.0, dt_scale=False,
                            dur_dx2tx=ss.constant(ss.years(delay))),
                sti.ART(art_initiation=1.0),
            ],
            **hiv_pars, **sim_kwargs,
        )

    # With delay: agents diagnosed in the first step (ti=1) should start ART at ti = 1 + delay_ti
    sim = make_sim(delay_years)
    hiv = sim.diseases.hiv
    dx_uids = hiv.diagnosed.uids
    n_alive = len(sim.people.alive.uids)
    assert len(dx_uids) == n_alive, 'Expected all living agents diagnosed'

    delay_ti = int(round(delay_years / sim.pars.dt.years))
    expected = hiv.ti_diagnosed[dx_uids] + delay_ti
    on_art_uids = hiv.on_art.uids
    assert np.allclose(hiv.ti_art[on_art_uids], expected[np.isin(dx_uids, on_art_uids)]), \
        f'Expected ti_art == ti_diagnosed + {delay_ti} for on-ART agents'

    # No-one should be on ART before the delay elapses
    # The sim runs (delay_years + 2) years; check the on_art ramp (index 0 is the start, before the first step)
    n_on_art = sim.results.hiv.on_art
    assert n_on_art[delay_ti] == 0, f'No agents should be on ART before ti={delay_ti + 1}, got {n_on_art[delay_ti]}'
    assert n_on_art[delay_ti + 1] > 0, f'Agents should be on ART by ti={delay_ti + 1}'

    # Default (no delay): agents diagnosed in the first step should be on ART after it
    sim2 = make_sim(0)
    hiv2 = sim2.diseases.hiv
    dx2 = hiv2.diagnosed.uids
    assert np.allclose(hiv2.ti_art[dx2], hiv2.ti_diagnosed[dx2]), \
        'Default dur_dx2tx=0 should leave ti_art == ti_diagnosed'
    assert sim2.results.hiv.on_art[1] > 0, 'With no delay, agents should be on ART from the first step'

    return sim, sim2


@sc.timer()
def test_hiv_care():
    """ HIV care's defaults change nothing; with loss to follow-up, fewer are on ART, and returning to care (where ART is offered again) raises it """
    sc.heading('Testing HIV care (linkage, loss to follow-up, return)...')

    def make_sim(care=None):
        intvs = [sti.HIVTest(test_prob_data=0.3)] + ([care] if care is not None else []) + [sti.ART()]
        return sti.Sim(diseases='hiv', interventions=intvs, n_agents=n_agents, start=2000, stop=2015, rand_seed=2, verbose=0)

    sims = ss.parallel(make_sim(), make_sim(sti.HIVCare()),
                       make_sim(sti.HIVCare(rate_loss=ss.peryear(2), rate_loss_art=ss.peryear(0.5))),
                       make_sim(sti.HIVCare(rate_loss=ss.peryear(2), rate_loss_art=ss.peryear(0.5), rate_return=ss.peryear(1)))).sims
    base, default, lost, back = sims
    for key in ['infected', 'on_art', 'new_deaths', 'diagnosed']:
        assert np.array_equal(base.results.hiv[key], default.results.hiv[key]), f'HIVCare() with its defaults changed hiv.{key}'

    n = lambda sim: sim.results.hiv.on_art[-12:].mean()
    assert n(lost) < n(base), f'Loss to follow-up should lower the number on ART ({n(lost)} vs {n(base)})'
    assert n(back) > n(lost), f'Returning to care, where ART is offered again, should raise it ({n(back)} vs {n(lost)})'
    assert back.interventions.hivcare.lost.any(), 'Some should be lost to follow-up'

    women = lambda sim, uids: np.where(sim.people.female[uids], 0.5, 0.0) # Testing probability for each agent
    sim = sti.Sim(diseases='hiv', interventions=[sti.HIVTest(test_prob_data=women), sti.HIVCare(), sti.ART()], n_agents=n_agents, start=2000, stop=2010, verbose=0).run()
    hiv = sim.diseases.hiv
    assert (hiv.diagnosed & sim.people.female).any() and not (hiv.diagnosed & sim.people.male).any(), 'A testing probability by agent should test only those it gives one to'
    return sims


@sc.timer()
def test_art_suppression_and_priority():
    """ Treatment failure lowers the share suppressed and regaining suppression raises it; a custom priority decides who starts under a target """
    sc.heading('Testing ART suppression rates and priority...')

    def make_sim(**art_pars):
        art = sti.ART(coverage=0.5, **art_pars)
        return sti.Sim(diseases='hiv', interventions=[sti.HIVTest(test_prob_data=0.5), art], n_agents=n_agents, start=2000, stop=2012, rand_seed=2, verbose=0)

    high_cd4 = lambda sim, uids: sim.diseases.hiv.cd4[uids] # Highest CD4 count first: the opposite of the default
    sims = ss.parallel(make_sim(), make_sim(rate_failure=ss.peryear(0.5)), make_sim(rate_failure=ss.peryear(0.5), rate_regain=ss.peryear(2)), make_sim(art_priority=high_cd4)).sims
    base, fail, both, high = sims
    share = lambda sim: sim.interventions.art.on_effective_art.sum()/max(sim.interventions.art.on_treatment.sum(), 1)
    assert share(base) == 1, 'All on ART are suppressed by default'
    assert share(fail) < share(both) < 1, f'Failure lowers the share suppressed, and regaining raises it ({share(fail):.2f}, {share(both):.2f})'

    cd4_at_start = lambda sim: np.nanmean(sim.interventions.art.cd4_preart[sim.interventions.art.on_treatment.uids])
    assert cd4_at_start(high) > cd4_at_start(base), 'A priority of the highest CD4 count should treat people with higher CD4 counts'
    return sims


@sc.timer()
def test_art_death_table():
    """ With art_death_table, a cohort on ART dies at the table's rates by time since starting ART and CD4 count at the start """
    sc.heading('Testing ART mortality by time on ART and CD4 count at the start...')
    rates = np.array([[0.4, 0.1], [0.1, 0.03], [0.2, 0.06]]) # Rows: 0-1, 1-2, 2+ years on ART; columns: CD4 below/above 450 at the start
    table = dict(dur=[0, 1, 2], cd4=[0, 449, 451, 2000], rates=rates[:, [0, 0, 1, 1]])
    hiv = sti.HIV(init_prev=1.0, init_diagnosed=ss.bernoulli(p=1), beta_m2f=0, rel_death_f=1) # Everyone starts ART at the start, and stays on it
    art = sti.ART(art_initiation=ss.bernoulli(p=1), dur_on_art=ss.constant(ss.years(100)), art_death_table=table, art_death_age=[(0, 200, 1.0)])
    sim = sti.Sim(n_agents=20e3, start=2000, stop=2003, diseases=hiv, interventions=[sti.HIVTest(test_prob_data=0), art], demographics=False, rand_seed=1, verbose=0).run()

    art = sim.interventions.art
    n = len(sim.people.uid)
    assert np.all(art.ti_art.raw[:n] == 0), 'Everyone should start ART at the start'
    dt = float(sim.t.dt.years)
    steps = np.arange(sim.t.npts)
    ti_dead = sim.people.ti_dead.raw[:n]
    last = np.where(np.isnan(ti_dead), steps[-1], ti_dead) # The last step each is alive at the start of
    high = art.cd4_preart.raw[:n] > 450
    for i, (lo, hi) in enumerate([(0, 1), (1, 2), (2, np.inf)]):
        band = steps[(steps*dt >= lo) & (steps*dt < hi)]
        for j, group in enumerate([~high, high]):
            years = dt*np.clip(last[group] + 1 - band[0], 0, len(band)).sum()
            deaths = np.isin(ti_dead[group], band).sum()
            est, se = deaths/years, np.sqrt(deaths)/years
            assert abs(est - rates[i, j]) < 4*se, f'Death rate {est:.3f} ± {se:.3f} on ART for {lo}-{hi} years, {"high" if j else "low"} CD4 at the start, should be {rates[i, j]}'
    return sim


@sc.timer()
def test_art_dur_reengage():
    """ With dur_reengage, those who stop ART are not restarted by a coverage target until it has passed, and then restart """
    sc.heading('Testing the time to restarting ART after stopping...')
    stratified = pd.DataFrame({'Year': [2000, 2000], 'AgeBin': ['[0,30)', '[30,200)'], 'p_art': [0.9, 0.9]})

    def make_sim(coverage, **kw):
        hiv = sti.HIV(init_prev=1.0, init_diagnosed=ss.bernoulli(p=1), beta_m2f=0)
        art = sti.ART(coverage=coverage, art_initiation=ss.bernoulli(p=1), dur_on_art=ss.constant(ss.years(1)), rel_art_mortality_effective=0, **kw)
        return sti.Sim(n_agents=2000, start=2000, stop=2004, diseases=hiv, interventions=[sti.HIVTest(test_prob_data=0), art], demographics=False, rand_seed=1, verbose=0)

    wait = dict(dur_reengage=ss.constant(ss.years(2)))
    sims = ss.parallel(make_sim(0.9), make_sim(0.9, **wait), make_sim(stratified, **wait), make_sim(None, **wait)).sims
    share = lambda sim, years: (sim.results.hiv.on_art/sim.results.hiv.infected)[(sim.t.yearvec >= years[0]) & (sim.t.yearvec < years[1])].mean()
    base, waits = sims[0], sims[1:]
    assert share(base, [2001.1, 2003]) > 0.85, 'Without dur_reengage, a coverage target restarts those who stop at once'
    for sim, label in zip(waits, ['a coverage target', 'a stratified coverage target', 'no coverage target']):
        assert share(sim, [2001.1, 2003]) < 0.15, f'Under {label}, those who stop ART should stay off it for dur_reengage, not {share(sim, [2001.1, 2003]):.2f} on it'
        assert share(sim, [2003.1, 2004]) > 0.85, f'Under {label}, those who stop ART should restart after dur_reengage, not {share(sim, [2003.1, 2004]):.2f} on it'
    return sims


@sc.timer()
def test_art_pars_given_to_hiv():
    """ ART's parameters can be given to HIV, which passes them on to ART, but not to both, nor without an ART """
    sc.heading('Testing ART parameters given to HIV...')
    kw = dict(n_agents=200, start=2000, stop=2001, verbose=0)
    dur = ss.constant(ss.years(7))
    sim = sti.Sim(diseases=sti.HIV(dur_on_art=dur, rate_art_dropout=ss.peryear(0.1)), interventions=[sti.HIVTest(), sti.ART()], **kw).init()
    art = sim.interventions.art
    assert isinstance(art.pars.dur_on_art, ss.constant) and art.pars.rate_art_dropout == ss.peryear(0.1), 'ART should take its parameters from HIV'
    assert sim.diseases.hiv.pars.dur_on_art is None
    with pytest.raises(ValueError):
        sti.Sim(diseases=sti.HIV(dur_on_art=dur), interventions=[sti.HIVTest(), sti.ART(dur_on_art=dur)], **kw).init()
    with pytest.raises(ValueError):
        sti.Sim(diseases=sti.HIV(dur_on_art=dur), **kw).init()
    return sim


@sc.timer()
def test_pn():
    """ PartnerNotification: with PN, more HIV diagnoses occur than without """
    sc.heading('Testing PartnerNotification...')

    def newly_diagnosed(sim):
        hiv = sim.diseases.hiv
        return (hiv.ti_diagnosed == hiv.ti).uids

    def make_sim(use_pn, rand_seed=1):
        hiv_test = sti.HIVTest(name='hiv_test', test_prob_data=0.3)
        intvs = [hiv_test]
        if use_pn:
            intvs.append(sti.PartnerNotification(
                eligibility=newly_diagnosed,
                test=hiv_test,
                p_notify_current=ss.bernoulli(p=0.7),
                p_attends_current=ss.bernoulli(p=0.7),
                p_notify_previous=ss.bernoulli(p=0.3),
                p_attends_previous=ss.bernoulli(p=0.5),
                name='pn',
            ))
        return hivsim.demo(
            'simple', run=False, plot=False,
            n_agents=5_000, dur=2, rand_seed=rand_seed, verbose=0, # Short, with enough agents that prior partners are always notified (at 1,000 agents for 5 years, some seeds notified none)
            networks=[sti.StructuredSexual(memory=ss.years(0.5))],
            interventions=intvs,
        )

    no_pn   = make_sim(use_pn=False); no_pn.run()
    with_pn = make_sim(use_pn=True);  with_pn.run()

    n_dx_no_pn   = int(no_pn.results.hiv_test.new_diagnoses.sum())
    n_dx_with_pn = int(with_pn.results.hiv_test.new_diagnoses.sum())
    assert n_dx_with_pn > n_dx_no_pn, \
        f'Expected more diagnoses with PN ({n_dx_with_pn}) than without ({n_dx_no_pn})'

    pn_res = with_pn.results.pn
    assert int(pn_res.new_attending.sum()) <= int(pn_res.new_notified.sum()), \
        'Attendance should not exceed notification'
    assert int(pn_res.new_notified_previous.sum()) > 0, 'Expected prior partners notified (memory= on the network)'
    return n_dx_no_pn, n_dx_with_pn


def test_pn_rates():
    """ pn_rates: edge-type and partner-sex stratification of the probability callable """
    sc.heading('Testing pn_rates stratification...')

    def evaluate(rates, partner_edges, edge_types, uids, female=None):
        """ Run a pn_rates callable against stubbed module/sim state. """
        nw = sc.dictobj(edge_types=edge_types)
        module = sc.dictobj(current_partner_edges=partner_edges, _cur_nw=nw)
        sim = sc.dictobj(people=sc.dictobj(female=female))
        return sti.pn_rates(rates)(module, sim, ss.uids(uids))

    # Single edge type: matched partner gets its rate, non-partner gets 0
    one = {'stable': 0}
    assert np.allclose(evaluate({'stable': 0.2}, {1: [0]}, one, [1, 2]), [0.2, 0.0])

    # Two edge types, incl. a partner reachable via both edges (rates summed)
    two = {'stable': 0, 'casual': 1}
    assert np.allclose(evaluate({'stable': 0.2, 'casual': 0.1}, {1: [0], 2: [1], 3: [0, 1]}, two, [1, 2, 3]),
                       [0.2, 0.1, 0.3])

    # Multi-edge probabilities sum but cap at 1
    assert np.allclose(evaluate({'stable': 0.8}, {1: [0, 0]}, one, [1]), [1.0])

    # Edge type absent from `rates` contributes 0 (the "pn_rates 0" case)
    assert np.allclose(evaluate({'stable': 0.5}, {1: [2]}, {'stable': 0, 'onetime': 2}, [1]), [0.0])

    # Empty current_partner_edges (e.g. the prior channel) -> all zeros
    assert np.allclose(evaluate({'stable': 0.5}, {}, one, [1, 2]), [0.0, 0.0])

    # Per-sex rates resolve by partner sex (uid 1 female, uid 2 male)
    female = np.array([False, True, False])
    assert np.allclose(evaluate({'stable': {'f': 0.8, 'm': 0.5}}, {1: [0], 2: [0]}, one, [1, 2], female),
                       [0.8, 0.5])

    # Mixing scalar and per-sex specs raises
    try:
        sti.pn_rates({'stable': {'f': 0.8, 'm': 0.5}, 'casual': 0.1})
        raise AssertionError('Expected ValueError for mixed scalar/dict spec')
    except ValueError:
        pass
    return


def test_pn_rates_sim():
    """ pn_rates through PartnerNotification.step() across one and two networks """
    sc.heading('Testing pn_rates in a running sim...')

    def newly_diagnosed(sim):
        hiv = sim.diseases.hiv
        return (hiv.ti_diagnosed == hiv.ti).uids

    def make_sim(current_rates, use_prior=False):
        # Notify/attend probs are deterministic (matched edge -> 1, else 0),
        # so current notifications reflect exactly which partners matched.
        hiv_test = sti.HIVTest(name='hiv_test', test_prob_data=0.3)
        pn = sti.PartnerNotification(
            eligibility=newly_diagnosed, test=hiv_test,
            p_notify_current=ss.bernoulli(p=sti.pn_rates(current_rates)),
            p_attends_current=ss.bernoulli(p=1.0),
            p_notify_previous=ss.bernoulli(p=0.5 if use_prior else 0.0),
            p_attends_previous=ss.bernoulli(p=1.0),
            name='pn',
        )
        networks = [sti.StructuredSexual(memory=ss.years(0.5) if use_prior else None)]
        return hivsim.demo('simple', run=False, plot=False, n_agents=2_000,
                           dur=2, rand_seed=1, verbose=0,
                           networks=networks, interventions=[hiv_test, pn])

    edge_types = sti.StructuredSexual().edge_types

    # Single network: matching rates notify partners; an unmatched edge type notifies none
    match = make_sim({k: 1.0 for k in edge_types}); match.run()
    none  = make_sim({'no_such_edge_type': 1.0});   none.run()
    n_match = int(match.results.pn.new_notified_current.sum())
    assert n_match > 0, f'Expected current notifications with matching rates, got {n_match}'
    assert int(none.results.pn.new_notified_current.sum()) == 0, 'Unmatched edge type should notify nobody'

    # With memory= (prior partners) also on, the current channel
    # still notifies via pn_rates. The prior channel is current-channel-blind:
    # pn_rates returns 0 there (covered deterministically in test_pn_rates).
    both = make_sim({k: 1.0 for k in edge_types}, use_prior=True); both.run()
    assert int(both.results.pn.new_notified_current.sum()) > 0, 'Expected current-channel notifications'
    return n_match


if __name__ == '__main__':
    do_plot = True
    sc.options(interactive=do_plot)
    T = sc.timer()

    r1  = test_art_specs(do_plot=do_plot)
    r2  = test_art_mixed_coverage(do_plot=do_plot)
    r3  = test_vmmc_specs(do_plot=do_plot)
    r3b = test_vmmc_hits_target(do_plot=do_plot)
    r4  = test_art_stratified_coverage(do_plot=do_plot)
    r5  = test_art_effects(do_plot=do_plot)
    r6  = test_art_no_pregnancy(do_plot=do_plot)
    r6a = test_art_pmtct_without_pregnancy()
    r6b = test_art_no_testing_warning_with_other_testing()
    r7  = test_art_coverage_matching(do_plot=do_plot)
    r8  = test_art_stratified_coverage_matching(do_plot=do_plot)
    r9  = test_art_reduces_mortality(do_plot=do_plot)
    r10 = test_art_parameter_sensitivity(do_plot=do_plot)
    r11 = test_art_duration(do_plot=do_plot)
    r11a = test_art_vls_coverage_stock_tracks_over_time(do_plot=do_plot)
    r11b = test_art_vls_coverage_stratified_stock()
    r11c = test_hiv_care()
    r11d = test_art_suppression_and_priority()
    r11e = test_art_pars_given_to_hiv()
    r11f = test_art_death_table()
    r11g = test_art_dur_reengage()
    r12 = test_pn()
    r13 = test_pn_rates()
    r14 = test_pn_rates_sim()

    T.toc()

    if do_plot:
        pl.show()
