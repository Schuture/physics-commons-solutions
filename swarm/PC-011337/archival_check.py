"""Reconstruct four WITHDRAWN table entries for the record, with no file output.

This standalone audit deliberately repeats the old assumptions, including
the unjustified singlet switch. It is never imported or run by the analysis.
"""
import json
import math
from pathlib import Path

from study_config import CENTRAL
from qs_identifiability import SYMMETRIC


def check():
    root = Path(__file__).resolve().parent
    old = json.loads((root / 'pythia_nec_results.json').read_text())
    parton = json.loads((root / 'nec_cgc_parton_results.json').read_text())
    f = old['facility_scan'][CENTRAL]
    q = next(r for r in parton['Qs_table'] if r['x'] == f['xB'])
    step = math.log(q['Qs_rcbk_au_cA10']/q['Qs_rcbk_au_cA05'])
    # Old assumed yield at the single nominal point only, including the
    # structure function, cross section conversion, two log widths and luminosity.
    y = f['Q2']/(f['xB']*f['sqrt_s']**2)
    n = 2*math.pi*(1/137.036)**2/f['Q2']*(1+(1-y)**2)*0.18*3.89379e11*0.5**2*10.
    print('Withdrawn entries only. These values are not estimates of precision.')
    for obs, expected in [('had_all', ('0.14','1.66')), ('had_EQ2', ('0.23','1.04'))]:
        variants = [old['eic_140_systematics'][k][obs]['R_lo'] for k in SYMMETRIC]
        half_range = (max(variants)-min(variants))/2
        tab = f['obs']
        full = tab[obs]['R_lo']
        shift = abs(tab[obs+'_cA05']['R_lo']-full)
        rate = 0.25*min(tab[obs]['cnt_p_lo']/10000., 1.)
        counting = 1.5*math.sqrt(2/(n*rate))
        switch = abs(tab[obs+'_singlet']['R_lo']-full)
        posted = tuple(f'{math.hypot(counting,half_range,extra)*step/shift:.2f}'
                       for extra in (0., switch))
        print(obs, 'old columns without and with switch', *posted)
        assert posted == expected


if __name__ == '__main__':
    check()
