"""
User API for creating an STI simulation
"""

import itertools
import numpy as np
import starsim as ss
import stisim as sti
import sciris as sc
from .data import loaders as stidata
from .data import downloaders as stidl
from .utils import _par_registry


class Sim(ss.Sim):
    """
    A subclass of starsim.Sim that is specifically designed for STI simulations.
    It initializes with a structured sexual network and includes STI-specific analyzers.

    Args:
        pars (dict): Parameters for the simulation
        label (str): A label for the simulation.
        people (ss.People): People object containing the agents in the simulation.
        demographics (ss.Demographics, list): Demographic modules to include.
        diseases (ss.Disease, list): Disease modules to include.
        networks (ss.Network, list): Network modules to include.
        interventions (ss.Intervention, list): Intervention modules to include.
        analyzers (ss.Analyzer, list): Analyzer modules to include.
        connectors (bool or list): If True, use default connectors; otherwise, provide a list of connectors.
        copy_inputs (bool): Whether to copy input parameters or not.
        data: Additional data to be used in the simulation.

        This class provides flexibility to initialize starsim modules in various ways. Default values are provided,
        so sti.Sim() can be called and generate a reasonable simulation without any inputs. Alternatively, modules can
        be passed in as strings by name, or as starsim modules. If a module is passed in as a string, it will be loaded
        from the stisim or starsim modules, and initialized with any parameters provided in the pars dictionary.

        Pars for each module can be provided via kwargs labeled with the format <module_type>_pars, e.g. disease_pars
        or network_pars, and should be a dictionary with keys corresponding to the module names.
        e.g.:

        ```python
        disease_pars = {
            'hiv': {'init_prev': 0.1,},
            'ng': {'init_prev': 0.05,}
        }
        ```

        Example usage:
        ```python
        sim = sti.Sim(diseases=['hiv', 'syphilis'])

        # The above will initialize a simulation for HIV and syphilis, using default parameters, including networks,
        # demographics, and connectors. If you want to specify parameters for the diseases, you can do so like this:

        sim = sti.Sim(diseases=['hiv', 'syphilis'],
                    disease_pars={
                        'hiv': {'init_prev': 0.1},
                        'syphilis': {'init_prev': 0.05}})
        ```

        You can also pass in custom parameters for the default modules, such as networks or demographics, like this:
        ```python
        sim = sti.Sim(network_pars={
                    'structuredsexual': dict(sw_seeking_rate=0.5),
                    'prenatalnet': dict(maternal_age=30),
        })
        ```

        These are all in addition to the standard starsim input style using module instances directly, e.g.:
        ```python
        sim = sti.Sim(diseases=[sti.HIV(init_prev=0.1), sti.Syphilis(init_prev=0.05)],
                      networks=[sti.StructuredSexual(sw_seeking_rate=0.5)])
        ```

        If parameters are provided for the same module type in more than one location (e.g. both in the pars dictionary
        and in the kwargs), the order of precedence is as follows:
        1. Parameters provided in the kwargs (e.g. disease_pars, network_pars)
        2. Parameters provided in the input args (e.g. diseases, networks)
        3. Parameters provided in the pars dictionary
        4. Default parameters defined in the sti.Sim.default_pars() method.
        5. Default parameters defined in each module's own class.
    """

    def __init__(self, pars=None, sim_pars=None, sti_pars=None, nw_pars=None, dem_pars=None,
                 label=None, people=None, demographics=None, diseases=None, networks=None,
                 interventions=None, analyzers=None, connectors=None, modules=None,
                 datafolder=None, data=None, **kwargs):

        # Inputs and defaults
        self.nw_pars = None     # Parameters for the networks - processed later
        self.sti_pars = None    # Parameters for the STIs - processed later
        self.dem_pars = None    # Demographic pars
        self.pars = None        # Parameters for the simulation - processed later
        self.datafolder = datafolder
        # self.stis = ss.ndict()   # Set during init, after processing the STIs

        # Call the constructor of the parent class WITHOUT pars or module args
        super().__init__(pars=None, label=label, data=data)
        self.pars = sti.SimPars()  # Make default parameters

        # Separate the parameters, storing sim pars now and saving module pars to process in init
        sim_kwargs = dict(label=label, people=people, demographics=demographics, diseases=diseases, networks=networks,
                    interventions=interventions, analyzers=analyzers, connectors=connectors, modules=modules)
        sim_kwargs = {key: val for key, val in sim_kwargs.items() if val is not None}
        updated_pars = self.separate_pars(pars, sim_pars, sti_pars, nw_pars, dem_pars, sim_kwargs, **kwargs)
        self.pars.update(updated_pars)
        return

    def separate_pars(self, pars=None, sim_pars=None, sti_pars=None, nw_pars=None, dem_pars=None,
                      sim_kwargs=None, **kwargs):
        """
        Sort all incoming pars into per-category dicts (sim, sti, nw, dem,
        connector). Most of the work is delegated to ``sti.route_pars``; this
        method handles sti.Sim-specific bits: legacy renames, nested per-module
        dicts (``hiv=dict(...)``), defaults, and stashing user-supplied pars
        (``_user_sti_pars``, ``_user_nw_pars``, ``_user_dem_pars``,
        ``_user_connector_pars``) for the two-phase init's XOR checks.

        ``route_pars`` prints one line per cross-category broadcast if the sim
        is verbose; see ``sti.route_pars`` for design.
        """
        merged = self.remap_pars(sc.mergedicts(pars, sim_kwargs, kwargs))

        # Pull out per-module nested dicts (e.g. hiv=dict(init_prev=0.05))
        # before flat routing — these aren't valid par-names themselves, but
        # their values contain sti pars scoped to a single disease module.
        sti_keys = _par_registry()['sti']
        nested_sti = {}
        for k in list(merged):
            v = merged[k]
            if isinstance(v, dict) and any(gk in sti_keys for gk in v):
                nested_sti[k] = merged.pop(k)

        routed = sti.route_pars(
            merged,
            sim_pars=sim_pars, sti_pars=sti_pars, nw_pars=nw_pars,
            dem_pars=dem_pars,
            strict=True, verbose=bool(merged.get('verbose', self.pars.verbose)),
        )

        if 'dur' in routed.sim: # A dur replaces the default stop, or with a stop given, the default start (stop=2035, dur=10 runs 2025-2035); all three given must agree
            self.pars['start' if 'stop' in routed.sim and 'start' not in routed.sim else 'stop'] = None

        self.sti_pars = sc.mergedicts(routed.sti, nested_sti, _copy=True)
        self.nw_pars  = sc.dcp(dict(routed.nw)) # Only those given: the network has its own defaults
        self.dem_pars = sc.mergedicts(sti.dem_pars(), routed.dem, _copy=True)

        # Track user-supplied contributions (excluding defaults) so process_*
        # methods can raise XOR errors when both a module and pars are given.
        self._user_sti_pars = {**routed.sti, **nested_sti}
        self._user_nw_pars  = dict(routed.nw)
        self._user_dem_pars = dict(routed.dem)
        self._user_connector_pars = {k:v for k,v in routed.connector.items() if k not in routed.sim} # Not those that are the sim's too, e.g. dt

        return routed.sim

    @staticmethod
    def remap_pars(pars):
        """
        Remap any parameter names to match the expected format for STIs and networks.
        This is useful for ensuring that parameters are correctly interpreted by the modules.
        """
        if 'beta' in pars and sc.isnumber(pars['beta']):
            pars['beta_m2f'] = pars.pop('beta')
        if 'location' in pars:
            if 'demographics' not in pars:
                pars['demographics'] = pars.pop('location')
            else:
                errormsg = f'Cannot use location={pars["location"]} when demographics are already specified'
                raise ValueError(errormsg)
        return pars

    def init(self, **kwargs):
        """
        Perform all initializations for the sim
        """
        # Process the STIs
        self.pars['diseases'] = self.process_stis()
        connectors = self.process_connectors()
        self.pars['connectors'] = ss.ndict(sc.tolist(self.pars['connectors']) + sc.tolist(connectors))

        # Process the network, and the condoms used on it
        self.pars['networks'] = self.process_networks()
        self.pars['connectors'] = ss.ndict(sc.tolist(self.pars['connectors']) + self.process_condoms())

        # Process the demographics
        demographics, people, total_pop = self.process_demographics()
        self.pars['demographics'] = demographics
        self.pars['people'] = people
        self.pars['total_pop'] = total_pop
        if self.pars['demographics'] is not None:
            self.pars.aging = True

        # Reset n_agents
        if self.pars['people'] is not None: self.pars['n_agents'] = len(self.pars['people'])

        super().init(**kwargs)  # Call the parent init method

        return self

    def plot(self, key=None, **kwargs):
        """
        Plot sim results. If key is the name of a disease in the sim (e.g. 'hiv'),
        shows a curated panel for that disease. Otherwise falls back to the
        standard starsim plot.

        Args:
            key (str/list): Result key(s) to plot, or a disease name for curated plots
            **kwargs: Passed to ss.Sim.plot()

        Returns:
            matplotlib.figure.Figure
        """
        if isinstance(key, str) and key in self.diseases:
            if key == 'hiv':
                key = [
                    'hiv_new_infections',
                    'hiv_new_deaths',
                    'hiv_infected',
                    'hiv_prevalence',
                    'hiv_on_art',
                    'alive',
                ]
        return super().plot(key=key, **kwargs)

    def init_results(self):
        """ Initialize the results, also keeping the sim's deaths and emigrants under their STIsim names (see `finalize_results()`) """
        super().init_results()
        if 'death' in self.results:
            kw = dict(module='People', shape=self.t.npts, timevec=self.t.timevec, dtype=float, scale=False, auto_plot=False)
            self.results += [ss.Result('new_deaths', label='Deaths', kind='flow', **kw),
                             ss.Result('new_emigrants', label='Emigrants', kind='flow', **kw),
                             ss.Result('cum_deaths', label='Cumulative deaths', kind='stock', **kw)]
        return

    def finalize_results(self):
        """ Copy Starsim's death and emigration to the names kept in `init_results()`, once they are scaled """
        super().finalize_results()
        res = self.results
        if 'death' in res:
            res.new_deaths[:] = res.death
            res.new_emigrants[:] = res.emigration
            res.cum_deaths[:] = np.cumsum(res.death)
        return

    def process_networks(self):
        """
        Process the network parameters to create network module.
        If networks are provided, they will be used; otherwise, use default networks (usual case)
        """
        nets = self.pars['networks']
        if isinstance(nets, ss.Module) or len(nets) > 0: # A single network, or a list or dict of them (len() of a network is its number of edges, zero before it runs)
            # XOR: user provided network instances AND network pars — refuse to guess.
            if self._user_nw_pars:
                raise ValueError(
                    f'Networks were provided as modules and network pars were also '
                    f'given ({sorted(self._user_nw_pars)}). Customize the module '
                    f'directly (e.g. `networks=[sti.StructuredSexual(debut_f=17)]`) '
                    f'OR pass pars and let sti.Sim build the default — not both.'
                )
            networks = self.pars['networks']

        else:
            # If no networks are provided, create them based on the network parameters
            networks = ss.ndict(sti.StructuredSexual(pars=self.nw_pars))
            demographics = self.pars['demographics']
            if sc.checktype(demographics, str): # A location, whose demographics are built next
                has_pregnancy = self.pars['use_pregnancy']
            else:
                modules = demographics.values() if isinstance(demographics, dict) else sc.tolist(demographics)
                has_pregnancy = any(isinstance(mod, ss.Pregnancy) for mod in modules)
            if has_pregnancy: # ss.Pregnancy makes the maternal network's edges
                networks.append(ss.PrenatalNet())
        return networks

    def process_condoms(self):
        """
        Condoms: for each disease with `eff_condom`, a modifier of its sexual transmission (`infection`) on every network that records condom use
        (`edges.condoms`, e.g. `sti.StructuredSexual`), which removes a share `eff_condom` of the risk of the acts in which a condom is used
        """
        nets = self.pars['networks']
        nets = nets.values() if isinstance(nets, dict) else sc.tolist(nets)
        names = [net.name for net in nets if 'condoms' in getattr(net, 'meta', {})]
        diseases = self.pars['diseases']
        diseases = diseases.values() if isinstance(diseases, dict) else sc.tolist(diseases)
        condoms = []
        if names:
            for dis in diseases:
                if isinstance(dis, ss.Module) and 'eff_condom' in dis.pars and 'infection' in getattr(dis, 'transitions', {}):
                    multiply = lambda sim, name=dis.name: 1 - float(sim.diseases[name].pars.eff_condom) # Read from the sim's own copy at each step, so a value set by name or fitted is used
                    condoms.append(ss.modify(f'{dis.name}.infection', multiply=multiply, frac=lambda net: net.edges.condoms, network=names, name=f'condoms_{dis.name}'))
        return condoms

    def process_demographics(self):
        """ Process the location to create people and demographics if not provided. """

        # If it's a string, do lots of work
        if sc.checktype(self.pars['demographics'], str):
            location = self.pars.pop('demographics')
            self.pars['demographics'] = ss.ndict()
            demographics = sc.autolist()

            if self.datafolder is None:
                # Check that the necessary data files are available
                indicators = ['age', 'deaths']
                if self.pars['use_pregnancy']: indicators.append('asfr')
                else: indicators.append('cbr')
                if self.pars['use_migration']: indicators.append('migration')
                start_year = ss.date(self.pars['start']).year
                ok, missing = stidl.check_downloaded(location, indicators, year=start_year)

                # If they aren't available, try to download them
                if not ok:
                    printmsg = (f'Could not find demographic data files for "{location}", attempting to download. '
                                f'Note that this requires an internet connection.')
                    print(printmsg, end='')
                    stidl.download_data(location=location, indicators=missing, start=start_year)

            # Each module gets its own copy of its pars, so its distributions are the module's (traced and seeded as
            # they are when the same module is passed in), not shared with self.dem_pars
            # Load birth or fertility rates and turn into module
            if self.pars['use_pregnancy']:
                fertility_rates = stidata.get_rates(location, 'asfr', self.datafolder)
                preg_pars = sc.dcp({k: v for k, v in self.dem_pars.items() if k in ss.Pregnancy().pars and k != 'fertility'})
                columns = dict(year='Time', age='AgeStart', value='Value')
                pregnancy = ss.Pregnancy(fertility_rate=fertility_rates, rate_per=1000, pars=preg_pars, columns=columns)
                demographics += pregnancy
            else:
                birth_rates = stidata.get_rates(location, 'birth', self.datafolder)
                birth_pars = sc.dcp({k: v for k, v in self.dem_pars.items() if k in ss.Births().pars.keys()})
                columns = dict(year='Time', value='Value')
                births = ss.Births(birth_rate=birth_rates, rate_per=1000, pars=birth_pars, columns=columns)
                demographics += births

            # Load death rates and turn into a module
            death_rates = stidata.get_rates(location, 'death', self.datafolder)
            death_pars = sc.dcp({k: v for k, v in self.dem_pars.items() if k in ss.Deaths().pars.keys()})
            columns = dict(year='Time', sex='Sex', age='AgeStart', value='Value')
            deaths = ss.Deaths(death_rate=death_rates, rate_per=1, pars=death_pars, columns=columns)
            demographics += deaths

            # Optionally add migration
            if self.pars['use_migration']:
                migration_data = stidata.get_rates(location, 'migration', self.datafolder)
                migration_pars = sc.dcp({k: v for k, v in self.dem_pars.items() if k in sti.Migration().pars.keys()})
                migration = sti.Migration(migration_data=migration_data, pars=migration_pars)
                demographics += migration

            # Load age data and create people
            age_data = stidata.get_age_distribution(location, year=self.pars.start, datafolder=self.datafolder)
            if self.pars['total_pop'] is not None:
                total_pop = int(self.pars['total_pop'])
            else:
                total_pop = int(age_data.value.sum() * self.pars['age_scale'])  # Age data values are in thousands
            age_data['value'] /= sum(age_data['value'])  # Normalize the age distribution
            people = ss.People(self.pars.n_agents, age_data=age_data)

        else:
            # XOR: demographics passed as modules AND demographic pars also given.
            if self._user_dem_pars:
                raise ValueError(
                    f'Demographics were provided as modules and demographic pars '
                    f'were also given ({sorted(self._user_dem_pars)}). Customize '
                    f'the modules directly OR pass a location string and let '
                    f'sti.Sim build the defaults — not both.'
                )
            demographics = self.pars['demographics']
            people = self.pars['people']
            total_pop = self.pars['total_pop']

        return demographics, people, total_pop

    def process_stis(self):
        """
        Look up a disease by its name and return the corresponding module.
        """
        disease_pars = self.pars['diseases']
        if not disease_pars:  # Handles e.g. ss.ndict()
            disease_pars = []
        else:
            disease_pars = sc.tolist(disease_pars)  # Ensure it's a list
        stis = sc.autolist()
        if len(disease_pars) == 0:
            return stis

        all_sti_pars = _par_registry()['sti']  # The names of all STI parameters
        sti_main_pars = {k: v for k, v in self.sti_pars.items() if k in all_sti_pars}
        remaining_pars = {k: v for k, v in self.sti_pars.items() if k not in all_sti_pars}

        # Check that the remaining parameters are keyed by STI, remapping them if needed
        sti_options, sti_mapping = sti.sti_aliases()  # Get the options and mapping
        sti_pars = {}
        for sparname, spardict in remaining_pars.items():
            if sparname not in sti_mapping.keys():
                raise ValueError(f'Parameters for STI {sparname} were provided, but this is not an inbuilt STI')
            else:
                sti_pars[sti_mapping[sparname]] = spardict

        # Construct or interpret the STIs from the pars
        for stidis in disease_pars:

            # If it's a string, convert to a module
            if sc.checktype(stidis, str):
                if stidis not in sti_options.keys():
                    errormsg = f'STI {stidis} is not one of the inbuilt options.'
                    raise ValueError(errormsg)

                # See if any parameters have been provided for this STI
                this_stitype_pars = {}
                if stidis in sti_pars.keys():
                    this_stitype_pars = sti_pars[stidis]
                final_pars = sc.mergedicts(sti_main_pars, this_stitype_pars)
                stis += sti.make_sti(stidis, pars=final_pars)

            elif isinstance(stidis, ss.Disease):
                # XOR: disease passed as an instance AND pars provided that would
                # have targeted it (flat sti pars, or a disease-keyed dict like
                # `hiv=dict(...)`). Refuse to guess which the user meant.
                disease_name = getattr(stidis, 'name', None)
                keyed_pars = sti_pars.get(disease_name, {}) if disease_name else {}
                if sti_main_pars or keyed_pars:
                    raise ValueError(
                        f'Disease "{disease_name}" was passed as an instance, but '
                        f'sti_pars were also provided ({sorted(set(sti_main_pars) | set(keyed_pars))}). '
                        f'Customize the module directly (e.g. `sti.HIV(rel_trans_acute=26)`) '
                        f'OR use the string form (`diseases="hiv"`) and let sti.Sim '
                        f'apply pars — not both.'
                    )
                stis += stidis
            else:
                raise ValueError(f"Invalid STI type: {type(stidis)}. Must be a str or a disease (e.g. sti.HIV()).")

        return stis

    def process_connectors(self):
        """
        Auto-add coinfection connectors for disease pairs that have a registered
        ``sti.<d1>_<d2>`` class (e.g. ``hiv_syph``, ``hiv_ng``). Skipped if the
        user already supplied any connectors — pass your own list to take full
        control, or ``connectors=False`` for none. Connector module pars (e.g. ``rel_sus_hiv_syph=3.5``) passed
        as kwargs to ``sti.Sim`` are routed to whichever auto-added connector
        accepts them.

        Auto-routing of kwargs only resolves against the default connector
        classes (``sti.merged_connector_pars``). Custom connectors supplied via
        ``connectors=[...]`` are not introspected — pass their pars to the
        constructor directly: ``connectors=[MyConn(rel_sus_hiv_syph=3.5)]``.
        Mixing ``connectors=[...]`` with kwargs that match default-connector
        pars raises rather than silently dropping them.
        """
        user_pars = self._user_connector_pars

        # pars['connectors'] may be None or empty (auto-add), False (no connectors),
        # a single Connector instance (whose own __len__ can return 0), a list, or an ndict.
        existing = self.pars['connectors']
        if existing is False:
            self.pars['connectors'] = ss.ndict()
            existing = True  # Treat as user-supplied so nothing is auto-added
        if isinstance(existing, ss.Connector) or existing:
            if user_pars:
                raise ValueError(
                    f'Got flat connector pars {sorted(user_pars)} but `connectors=` '
                    f'was also supplied. Pass pars to the connector constructor directly.'
                )
            return []

        connectors = []
        consumed = set()
        diseases = [(m.name, m) for m in self.pars['diseases']]
        for (k1, m1), (k2, m2) in itertools.combinations(diseases, 2):
            if (cls := getattr(sti, f'{k1}_{k2}', None)) is not None:
                args = (m1, m2)
            elif (cls := getattr(sti, f'{k2}_{k1}', None)) is not None:
                args = (m2, m1)  # reversed to match class name
            else:
                continue
            if cls is sti.hiv_bv and not isinstance(args[1], sti.BV):
                cls = sti.hiv_simplebv  # SimpleBV is also named 'bv' but has no CST states
            accepted = set(cls(None, None).pars.keys())
            kwargs = {k: v for k, v in user_pars.items() if k in accepted}
            consumed.update(kwargs)
            connectors.append(cls(*args, **kwargs))

        if (unused := set(user_pars) - consumed):
            raise ValueError(
                f'Unused connector par(s): {sorted(unused)}. The matching '
                f'connector(s) were not auto-added because the required disease '
                f'pair is not in the sim.'
            )
        return connectors

