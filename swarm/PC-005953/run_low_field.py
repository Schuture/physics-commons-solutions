"""Extend the 45-degree sweep using the same coarse and fine retrieval as Suite 1b."""
import json
from paths import DATA_DIR, json_safe
from run_suite12 import eval_point, fmt
from refine_suite12 import refine_rows

WAVELENGTHS = (1600, 1300, 1030, 2000, 800)
MILLI_AU = (8, 7, 6, 5, 4)


def midpoint_800():
    """Separate sub-0.009 check at 800 nm, excluded from the fixed scan."""
    r = eval_point(3, 7.8, 1.90, .0085, 800, 45.0, T2_fs=2.0, do_inter=False)
    item = refine_rows([r])[0]
    path = DATA_DIR / 'weak_800_posted.json'
    path.write_text(json.dumps(json_safe(item), indent=1, allow_nan=False) + '\n')
    print(fmt(item), flush=True)


def main():
    coarse, fine = [], []
    for m in MILLI_AU:
        for lam in WAVELENGTHS:
            r = eval_point(3, 7.8, 1.90, m / 1000, lam, 45.0, T2_fs=2.0, do_inter=False)
            coarse.append(r)
            fine.extend(refine_rows([r]))
            print(fmt(fine[-1]), flush=True)
            for name, rows in [('low', coarse), ('low_fine', fine)]:
                path = DATA_DIR / f'suite1b_phi45_{name}.json'
                out = sorted(rows, key=lambda x: (x['lam_nm'], x['F0']))
                path.write_text(json.dumps(json_safe(out), indent=1, allow_nan=False) + '\n')
    midpoint_800()


if __name__ == '__main__':
    main()
