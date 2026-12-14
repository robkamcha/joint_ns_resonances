# ALS NA LANGE TIJD NIET CONVERGEERT -> STOP RUN EN STEL PRIORS BIJ! 
# updated version of PE_with_resonances_update2.py (now the resonances are treated better (distinction between N and NMAX, bug for N=0 fixed))

import numpy as np
import random
import matplotlib.pyplot as plt
import argparse, os, sys, json, copy, gc


from bilby.gw.source import lal_binary_neutron_star_relative_binning
from bilby.gw.transdimensional_source_models import bns_with_resonances_factory
from bilby.gw.likelihood.relative import RelativeBinningGravitationalWaveTransient
import bilby

from tbilby.core.prior.order_stats import TransdimensionalConditionalAscendingOrderStatPrior
import tbilby

parser = argparse.ArgumentParser()
parser.add_argument("--star", type=int, required=True, help="index into population.json (0-49999)")
parser.add_argument("--run", type=int, required=True, help="run number, used to index outdir")
parser.add_argument("--name_run", type=str, required=True)
parser.add_argument("--noise_seed", type=int, default=None, help="seed for the noise realisation; random if not given")
args = parser.parse_args()

# If no seed is given, draw one, so it can still be recorded and reused later
noise_seed = args.noise_seed if args.noise_seed is not None else random.SystemRandom().randrange(2**31)
print(f"Noise seed: {noise_seed}")

chosen_star = args.star
outdir = f"results/NS_resonance_transdimensional/{args.name_run}/star_{args.run}"
label = f"star_{args.run}"


logger = bilby.core.utils.logger
sampling_frequency = 8192.0
trigger_time = 1384782888.6
detectors = ["ET"]
maximum_frequency = sampling_frequency // 2
minimum_frequency = 5 
roll_off = 0.4
duration = 1500 # s
post_trigger_duration = 5 #s
end_time = trigger_time + post_trigger_duration
start_time = end_time - duration

psd_duration = 32 * duration
psd_start_time = start_time - psd_duration
psd_end_time = start_time

# choose random number of resonances: 0, 1 or 2
NMAX = 0                   # largest model the sampler may explore
N = random.randint(0, 0)   # injected number of resonances

bns_with_resonances = bns_with_resonances_factory(NMAX)

with open("population.json", "r") as file:
    population = json.load(file)

if N == 2:
    f00 = population['f_0'][chosen_star]
    f01 = population['f_1'][chosen_star]
    dphi0 = population['phase_shift'][random.randint(0, 49999)]
    dphi1 = population['phase_shift'][random.randint(0, 49999)]
elif N == 1:
    f00 = population['f_0'][chosen_star]
    f01 = 0
    dphi0 = population['phase_shift'][random.randint(0, 49999)]
    dphi1 = 0
else:
    f00 = 0
    f01 = 0
    dphi0 = 0
    dphi1 = 0

parameter_dict = {
    'mass_1_source': population['mass_1'][chosen_star],
    'mass_2_source': population['mass_2'][chosen_star],
    'a_1': population['a_1'][chosen_star],
    'a_2': population['a_2'][chosen_star],
    'lambda_1': population['lambda_1'][chosen_star],
    'lambda_2': population['lambda_2'][chosen_star],
    'tilt_1': population['tilt_1'][chosen_star], 
    'tilt_2': population['tilt_2'][chosen_star],
    'phi_12': population['phi_12'][chosen_star],
    'phi_jl': population['phi_jl'][chosen_star],
    'luminosity_distance': population['luminosity_distance'][chosen_star],  # Mpc
    'theta_jn': population['theta_jn'][chosen_star],
    'phase': population['phase'][chosen_star],
    'ra': population['ra'][chosen_star],
    'dec': population['dec'][chosen_star],
    'geocent_time': trigger_time,
    'psi': population['psi'][chosen_star],
    'n': N,
    'f00': f00,
    'f01': f01,
    'dphi0': dphi0,
    'dphi1': dphi1,
}
del population
gc.collect()

# The masses above are source-frame. bilby converts '*_source' keys to detector frame as
# (1 + z) * m, with z from luminosity_distance, but a plain 'chirp_mass' is never converted.
# The sampler works in detector-frame chirp_mass, so chirp_mass/mass_ratio (and the prior
# centred on chirp_mass below) must be detector-frame.
_detector_frame_parameters, _ = bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters(parameter_dict)
mass_1_detector = _detector_frame_parameters['mass_1']
mass_2_detector = _detector_frame_parameters['mass_2']
mc_injected = bilby.gw.conversion.component_masses_to_chirp_mass(mass_1=mass_1_detector, mass_2=mass_2_detector)
q_injected = bilby.gw.conversion.component_masses_to_mass_ratio(mass_1=parameter_dict['mass_1_source'], mass_2=parameter_dict['mass_2_source'])

parameter_dict['chirp_mass'] = mc_injected
parameter_dict['mass_ratio'] = q_injected

approx_duration = bilby.gw.utils.calculate_time_to_merger(minimum_frequency, mass_1_detector, mass_2_detector, safety = 1.2) # Duration of signal depends on detector frame masses
duration = np.ceil(approx_duration + 4.) # Should last about ~2 hrs

print("\n")
print(f"Approximate duration of signal: {approx_duration:.2f} s, {approx_duration/3600:.2f} hrs")
print("\n")

# ── Waveform generators ────────────────────────────────────────────────────────
waveform_arguments = dict(
    minimum_frequency=minimum_frequency,
    maximum_frequency=maximum_frequency,
    reference_frequency=minimum_frequency,
    waveform_approximant="IMRPhenomXAS_NRTidalv3",
)
waveform_generator = bilby.gw.waveform_generator.WaveformGenerator(
    duration=duration,
    sampling_frequency=sampling_frequency,
    frequency_domain_source_model=bns_with_resonances,
    parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_neutron_star_parameters,
    waveform_arguments=waveform_arguments,
)


# ── Setup ifos ───────────────────────────────────────────────────────────────
ifo_list = bilby.gw.detector.InterferometerList(detectors)

# Newer bilby uses its own RNG; older versions use the global numpy RNG. Seed both.
bilby.core.utils.random.seed(noise_seed)
np.random.seed(noise_seed)

ifo_list.set_strain_data_from_power_spectral_densities(
    sampling_frequency=sampling_frequency,
    duration=duration,
    start_time=start_time,
)

# Don't let the sampler inherit the noise seed through the global numpy state
np.random.seed(None)

print("Injecting signal...")
ifo_list.inject_signal(
    waveform_generator=waveform_generator, 
    parameters=parameter_dict,
    earth_rotation=False
)

def get_network_snr(ifos, wf_gen, parameters):
    ifos = copy.deepcopy(ifos) # Don't modify the original ifos
    network_snr = 0.0
    injection_polarisations = wf_gen.frequency_domain_strain(parameters)

    for ifo in ifos:
        ifo_polarisations = ifo.get_detector_response(injection_polarisations, parameters, earth_rotation=False)
        ifo_snr_squared = ifo.optimal_snr_squared(ifo_polarisations)
        network_snr += ifo_snr_squared

    return np.sqrt(network_snr)

network_snr = get_network_snr(ifo_list, waveform_generator, parameter_dict)
print(f"Network SNR: {network_snr:.2f}")

if not (12 <= network_snr <= 500):
    print(f"SNR {network_snr:.1f} outside [12, 500], skipping star {chosen_star}")
    sys.exit(3)

# Only now that the star is accepted: create the outdir and record the star
os.makedirs(outdir, exist_ok=True)
# keep track of the noise seed
with open(os.path.join(outdir, "noise_seed.txt"), "w") as f:
    f.write(str(noise_seed))
# keep a record of which population entry this run used
with open(os.path.join(outdir, "star_index.txt"), "w") as f:
    f.write(str(chosen_star))


# ── Likelihood ─────────────────────────────────────────────────────────────────
print("Setting up likelihood...")
likelihood = RelativeBinningGravitationalWaveTransient(
    interferometers=ifo_list,
    waveform_generator=waveform_generator,
    fiducial_parameters=parameter_dict, # for now we pass the injection parameters as the fiducial parameters, in reality we don't necessarily know them a priori,
    epsilon=0.01
)


# ── Priors ─────────────────────────────────────────────────────────────────────
print("Setting up transdimensional priors...")
# Define the transdimensional prior dictionary for the resonance parameters
class ResonanceTransdimensionalfrequencyPrior(TransdimensionalConditionalAscendingOrderStatPrior):
    def transdimensional_condition_function(self, **required_variables):
        if len(self.f0) > 0:
            self._prev_val = self.f0[-1]
            self._this_order_num = self.f0.shape[0] + 1
        else:
            self._this_order_num = 1
            if isinstance(self.n, np.ndarray):
                self._prev_val = self.minimum * np.ones(self.n.shape)
        try:
            self._tot_order_num = self.n.astype(int)
        except Exception:
            self._tot_order_num = int(self.n)
        return dict(
            _prev_val=self._prev_val,
            _this_order_num=self._this_order_num,
            _tot_order_num=self._tot_order_num,
        )

priors = bilby.core.prior.dict.ConditionalPriorDict()

### Set up resonance priors
priors = tbilby.core.base.create_transdimensional_priors(
    transdimensional_prior_class=ResonanceTransdimensionalfrequencyPrior,
    param_name='f0',
    nmax=NMAX,
    nested_conditional_transdimensional_params=['f0'],
    conditional_transdimensional_params=[],
    conditional_params=['n'],
    prior_dict_to_add=priors,
    SaveConditionFunctionsToFile=False,
    minimum=minimum_frequency, maximum=350.0, prev_val=minimum_frequency, this_order_num=1,
)

priors['n'] = tbilby.core.prior.DiscreteUniform(0, NMAX, 'N_resonances')
for i in range(NMAX):
    priors[f'dphi{i}'] = bilby.core.prior.LogUniform(1e-4, 10, f'dphi{i}')


print("Setting up bilby priors...")
### Set up BNS priors
    # Use tight prior on chirp mass as this is well-measured
    # Fix sky location and tc as earth rotation will constrain these well

priors['chirp_mass'] = bilby.core.prior.Gaussian(
    mu=mc_injected, sigma=0.1, name='chirp_mass', latex_label='$\\mathcal{M}$', unit='$M_\\odot$')
priors['mass_ratio'] = bilby.core.prior.Uniform(
    minimum=0.5, maximum=1.0, name='mass_ratio', latex_label='$q$')
priors['luminosity_distance'] = bilby.core.prior.Uniform(
    minimum=100, maximum=2000,
    name='luminosity_distance', latex_label='$d_L$', unit='Mpc')
priors['geocent_time'] = bilby.core.prior.DeltaFunction(
    peak=trigger_time, name='geocent_time')
priors['ra'] = bilby.core.prior.DeltaFunction(
    peak=0, name='ra')
priors['dec'] = bilby.core.prior.DeltaFunction(
    peak=0, name='dec')
priors['theta_jn'] = bilby.core.prior.Sine(name='theta_jn')
priors['psi'] = bilby.core.prior.Uniform(
    0, np.pi, name='psi', boundary='periodic')
priors['phase'] = bilby.core.prior.Uniform(
    0, 2 * np.pi, name='phase', boundary='periodic')
priors['a_1'] = bilby.core.prior.Uniform(0, 0.05, name='a_1') # NSs are expected to have low spins, so we restrict the prior to a small range
priors['a_2'] = bilby.core.prior.Uniform(0, 0.05, name='a_2')
priors['tilt_1'] = bilby.core.prior.DeltaFunction(peak=0.0, name='tilt_1') # IMRPhenomXAS_NRTidalv3 is aligned-spin only
priors['tilt_2'] = bilby.core.prior.DeltaFunction(peak=0.0, name='tilt_2')
priors['lambda_1'] = bilby.core.prior.Uniform(0, 5000, name='lambda_1')
priors['lambda_2'] = bilby.core.prior.Uniform(0, 5000, name='lambda_2')


# ── Sampling ───────────────────────────────────────────────────────────────────
print("Sampling...")
result = bilby.core.sampler.run_sampler(
    likelihood,
    priors,
    sampler="dynesty",
    sample="acceptance-walk", # acceptance-walk, gaat sample point pakken op einde walk, kijk is likelihood hoger? Ja: accepteer, Nee: accepteer met kleine probabiliteit (kan sneller runnen)
    #sample="rwalk", 
    nlive=2000, # als te laag, kan grillige structuren krijgen
    #nact=80, # van rwalk
    naccept=60, # target stappen die je moet accepteren
    outdir=outdir,
    label=label,
    resume=True,
    npool=32, # aantal cores
)

print("\n")
print("Done sampling!")
print("\n")

print("\n")
print("Making corner plot...")
print("\n")

posterior = result.posterior
n_samples = posterior['n'].round().astype(int)
counts = n_samples.value_counts().sort_index()
n_best = int(counts.idxmax())

print("Posterior samples per number of resonances:")
for n_val, c in counts.items():
    print(f"  n={n_val}: {c} samples ({c / len(posterior):.1%})")
for n_val, c in counts.items():
    if n_val != n_best:
        print(f"  ln BF (n={n_best} vs n={n_val}) = {np.log(counts[n_best] / c):.2f}")
print(f"Preferred model: n={n_best} (injected N={N})\n")

post_best = posterior[n_samples == n_best]

base_params = ["chirp_mass", "mass_ratio", "a_1", "a_2",
               "luminosity_distance", "lambda_1", "lambda_2"]

# ── Which resonance parameters exist in the posterior ─────────────────────────
f_cols = sorted(c for c in posterior.columns if c.startswith("f0"))
dphi_cols = sorted(c for c in posterior.columns if c.startswith("dphi"))

if n_best == 0:
    f_plot, dphi_plot = [], []
else:
    # f0: the active parameter(s) have valid (non-NaN) samples in this model
    f_valid = {c: post_best[c].notna().sum() for c in f_cols}
    f_plot = sorted(sorted(f_valid, key=f_valid.get, reverse=True)[:n_best])

    # dphi: no NaN marker (plain LogUniform prior), so pick the n_best columns whose
    # posterior is narrowest relative to the prior (in log10); unused ones just return the prior
    prior_std = (np.log10(10) - np.log10(1e-4)) / np.sqrt(12)
    width = {c: np.log10(post_best[c].dropna()).std() / prior_std for c in dphi_cols}
    dphi_plot = sorted(sorted(width, key=width.get)[:n_best])

    print(f"f0 valid-sample counts: {f_valid} -> using {f_plot}")
    print(f"dphi posterior/prior width: {width} -> using {dphi_plot}")
    if [c[-1] for c in f_plot] != [c[-1] for c in dphi_plot]:
        print("WARNING: f0 and dphi indices disagree, check this run by hand.")

parameters_to_plot = base_params + f_plot + dphi_plot

# ── Truths: only for resonances that were actually injected (index < N) ───────
truths_to_plot = []
for p in parameters_to_plot:
    if p.startswith("f0") or p.startswith("dphi"):
        truths_to_plot.append(parameter_dict[p] if int(p[-1]) < N else None)
    else:
        truths_to_plot.append(parameter_dict[p])

# ── One corner plot ───────────────────────────────────────────────────────────
result_best = copy.deepcopy(result)
result_best.posterior = post_best.dropna(subset=parameters_to_plot)

if len(result_best.posterior) > len(parameters_to_plot) + 1:
    result_best.plot_corner(
        parameters=parameters_to_plot,
        truths=truths_to_plot,
        save=True,
        filename=os.path.join(outdir, f"{label}_corner_n{n_best}.png"),
    )
else:
    print("Too few samples in the preferred model to make a corner plot.")

print("\n")
print("Corner plot made!")
print("\n")