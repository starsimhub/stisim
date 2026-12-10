"""
Every parameter that should change the epidemic does: a parameter that is set but never read (e.g. condoms, which once had no effect at all
on infections) passes every test of what it is set to, so these check what it does
"""
import pytest
import sciris as sc
import starsim as ss
import stisim as sti

diseases = ['hiv', 'ng', 'ct'] # Each with eff_condom > 0
base = dict(condoms=0.5) # Condom use in half of acts, so both raising and removing it, or its efficacy, can show


def infections(condoms=base['condoms'], nw=None, **pars):
    """ Cumulative infections by disease, with the given condom use, network parameters, and disease parameters (by disease) """
    nets = sti.StructuredSexual(condom_data=condoms, **(nw or {}))
    dis = [getattr(sti, cls)(**pars.get(name, {})) for name,cls in dict(hiv='HIV', ng='Gonorrhea', ct='Chlamydia').items()]
    sim = sti.Sim(diseases=dis, networks=nets, n_agents=3000, start=2000, stop=2015, rand_seed=1, verbose=0).run()
    return sc.objdict({d: sim.results[d].cum_infections[-1] for d in diseases})


# Each change, and whether it should give fewer (-1) or more (+1) infections of every disease
changes = dict(
    more_condoms = (dict(condoms=0.9), -1),
    no_condoms = (dict(condoms=0.0), +1),
    no_condom_efficacy = ({d: dict(eff_condom=0.0) for d in diseases}, +1),
    more_acts = (dict(nw=dict(acts=ss.lognormal(ss.freqperyear(160), ss.freqperyear(30)))), +1),
)


@pytest.fixture(scope='module')
def reference():
    return infections()


@pytest.mark.parametrize('key', list(changes))
def test_effect(key, reference):
    """ Each change moves every disease's infections the way it should, by more than chance would (the same seed, so only the change differs) """
    change, sign = changes[key]
    out = infections(**change)
    for d in diseases:
        diff = out[d] - reference[d]
        assert sign*diff > 0.05*reference[d], f'{key}: {d} infections went from {reference[d]:n} to {out[d]:n}, but should have {"risen" if sign > 0 else "fallen"} clearly'
    return out


def test_condom_efficacy_alone():
    """ With no condom use, the condoms' efficacy changes nothing; with full use and full efficacy, there is no sexual transmission """
    none = infections(condoms=0.0)
    assert none == infections(condoms=0.0, **{d: dict(eff_condom=0.0) for d in diseases}), 'Efficacy changed infections without condoms'
    full = infections(condoms=1.0, **{d: dict(eff_condom=1.0) for d in diseases})
    init = infections(condoms=1.0, **{d: dict(eff_condom=1.0, beta_m2f=0.0) for d in diseases})
    assert full == init, f'Condoms used in every act, and fully effective, still let infections through: {full} vs {init} with no transmission at all'
    return full


if __name__ == '__main__':
    T = sc.timer()
    ref = infections()
    for key in changes:
        test_effect(key, ref)
    test_condom_efficacy_alone()
    T.toc()
