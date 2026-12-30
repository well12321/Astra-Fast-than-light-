"""Conditional scales. No estimator for total device operating energy is supplied."""
from __future__ import annotations
import math,csv,json,sys
from pathlib import Path
from fractions import Fraction as Q
def lab(root):
    c=299792458
    h=6.62607015e-34
    hb=h/(2*math.pi)
    M=10**6
    R=10.
    G=6.67430e-11
    length=1064.e-9
    omega=2*math.pi*c/length
    seconds=2.**(-20)*G*M/c**3
    with (root/'witness.csv').open(encoding='utf8',newline='') as f:
        reference=next(x for x in csv.DictReader(f) if float(x['u'])==67)
    moments=json.loads((root/'moments.json').read_text(encoding='utf8'))
    spectra=json.loads((root/'spectral_checks.json').read_text(encoding='utf8'))
    checks=json.loads((root/'response.json').read_text(encoding='utf8'))
    opt=json.loads((root/'peak_K1024.json').read_text(encoding='utf8'))
    delays={'single_free_u67':float(reference['free_E']),
            'single_near_u67':float(reference['near_E']),
            'single_far_u67':float(reference['far_E']),
            'free_plateau_mean':moments['free_E_mean_train'],
            'near_plateau_fundamental':spectra['series']['near_E']['fundamental_amplitude']}
    protocol={}
    for name,value in delays.items():
        dt=seconds*value
        phase=omega*dt
        number=1/(4*math.sin(phase)**2)
        joule=hb*omega*number
        protocol[name]={'shift_s':dt,'phase_rad':phase,'photons_snr_one':number,
                        'probe_energy_J':joule,'ratio_to_total_mass_energy':joule/(M*c*c)}
        if abs(math.sqrt(4*number)*abs(math.sin(phase))-1)>1e-14:raise ArithmeticError('homodyne')
    # A separate test of state widths, without an intermediate measurement.
    # This is not a lower bound on a detector with sequential readout.
    tau=6*R/c
    reduced_mass=0.5
    width=math.sqrt(hb*tau/(2*reduced_mass))
    displacement=checks['single']['metrics']['peak_range_m']
    data=dict(lambda_m=length,hbar=hb,angular_frequency=omega,seconds_per_coefficient=seconds,
              assumed_mass_energy=M*c*c,coherent_homodyne=protocol,
              equal_mass_preparation_test={'reduced_mass_kg':reduced_mass,'separation_s':tau,
              'two_width_max_at_least_m':width,'ratio_to_sampled_free_displacement':width/displacement,
              'mass_if_both_widths_below_sampled_peak_kg':hb*tau/(2*displacement**2)})
    for tag in ('single','train'):
        entry=opt[tag]
        data[tag]={'joint_peak_s':[seconds*float(entry[k]) for k in ('lower','upper')],
                   'near_joint_peak_s':[seconds*float(entry['near']['O'][k]) for k in ('lower','upper')],
                   'max_residual_for_positive_joint_bound_m':seconds*c*float(entry['lower'])/2}
    (root/'scales.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf8')
    print('Ideal single-mode phase readout at u=67, free:',protocol['single_free_u67'])
    return data
if __name__=='__main__':lab(Path(sys.argv[1]))
