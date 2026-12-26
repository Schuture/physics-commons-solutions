"""Generate the reader-facing work tables from the CSV files."""
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parent
NAMES={'G0':'Σ5(310) tilt','G1':'Σ3(112) twin','G2':'Σ5(210) tilt','G3':'Σ5(001) twist',
       'G4':'Σ5(100)/(430) asymmetric tilt','G5':'Σ17(410) tilt',
       'G6':'Σ29(100)/(21,20,0) asymmetric tilt',
       'B4':'Σ5(100)/(430), 1,320 Fe','B5':'Σ17(410), 1,632 Fe'}
MODELS={'pace':'PACE','nqc':'NQC-PACE','wen':'Wen','kumar':'Kumar'}


def load(name):
    with (ROOT/'data'/name).open() as f:
        return list(csv.DictReader(f))


def num(r,k,d=3):
    return f'{float(r[k]):.{d}f}'.replace('-','−')


def row(fields):
    return '| '+' | '.join(str(x) for x in fields)+' |'


def main():
    cells=load('gb_h_decohesion.csv')+load('gb_h_large.csv')
    splits=load('split_sensitivity.csv')
    out=['# Work of separation at each inventory','',
         'All works, changes and spreads are in J/m². Γ is the H count divided by the area of one interface, in H/Å². The two numbers under L+U are H counts on the lower and upper products. Each row compares a specified partition to the intact state at the same total H count. See [Section 2 of the solution](solution.md#2-independent-searches-at-fixed-coverage) for the search and screening rules.','',
         'The selected work W uses the three separately minimized energies after refinement. ΔW is W minus clean W₀. The population standard deviation s and 10th–90th percentiles describe the independent combinations of accepted random starts. The column s½ describes the spread when selecting minima from uniformly drawn half-size subsets of accepted starts. The two half-search values use minima from disjoint halves of the random starts, before refinement or extra seeds. They need not bracket W. A and V give attempted starts per system and valid counts in order G/L/U. Rounding is for display.','',
         'Full precision is in [small cells](data/gb_h_decohesion.csv) and [larger cells](data/gb_h_large.csv). [Additional splits](#additional-splits) appear below.','']
    for label,name in NAMES.items():
        out.extend([f'## {label} · {name}','',
                    '| Model | Γ | L+U | W₀ | W | ΔW | s | s½ | 10–90% | Halves 1 / 2 | A | V (G/L/U) |',
                    '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|'])
        for r in cells:
            if r['label']!=label:
                continue
            assert r['G_starts']==r['L_starts']==r['U_starts']
            out.append(row([MODELS[r['pot']],num(r,'gamma_H_A2',4),
                 f"{r['n_h_lower']}+{r['n_h_upper']}",num(r,'W_sep_0_Jm2'),
                 '**'+num(r,'W_sep_relax_Jm2')+'**',num(r,'dW_sep_Jm2'),num(r,'W_sd_Jm2'),
                 num(r,'W_subset_sd_Jm2'),num(r,'W_p10_Jm2')+' to '+num(r,'W_p90_Jm2'),
                 num(r,'W_half1_Jm2')+' / '+num(r,'W_half2_Jm2'),r['G_starts'],
                 '/'.join(r[b+'_accepted'] for b in 'GLU')]))
        out.append('')
    out.extend(['## Additional splits','',
                'The intact energy is held fixed. W change is alternative minus primary at the same inventory. A star identifies the originally posted partition for this model when it differs from the primary. PACE and NQC-PACE also test each other’s posted allocations. Each asymmetric small cell includes the transfer of one H from U to L. A face with zero H contributes the clean energy. See [split_sensitivity.csv](data/split_sensitivity.csv) for the sampling counts and reason for each test.','',
                '| ID | Model | H | Primary L+U | Alternative L+U | W | W change | s |',
                '|---|---|---:|---:|---:|---:|---:|---:|'])
    for r in splits:
        if r['reason']=='primary':
            continue
        n=int(r['n_h'])
        s=' ★' if int(r['posted_split']) else ''
        out.append(row([r['label'],MODELS[r['pot']],n,f'{n//2}+{n-n//2}',
                        f"{r['n_h_lower']}+{r['n_h_upper']}"+s,
                        num(r,'W_sep_relax_Jm2'),num(r,'change_from_primary_Jm2'),num(r,'W_sd_Jm2')]))
    (ROOT/'WORKS.md').write_text('\n'.join(out)+'\n')


if __name__=='__main__':
    main()
