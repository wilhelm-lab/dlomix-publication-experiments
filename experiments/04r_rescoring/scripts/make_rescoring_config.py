"""Create an Oktoberfest (DLOmix) rescoring config for one PTM x analyzer FragPipe search.

- fragment tolerance: the value chosen by MSFragger's parameter optimization (FragPipe log), falling back
  to the tolerance in fragger.params if no optimization result is found; for IT a ppm value is converted
  to Da at m/z 1000
- PTM variable mod: MSFragger pepXML notation <residue>[<rounded residue+mod mass>], checked against the pepXML
- intensity model: the arm's DLOmix pipeline for that PTM group (ARMS); iRT disabled (zero_irt)

usage: python make_rescoring_config.py <OT|IT> <PTM key> --out-root DIR [--strategy ARM] [--source DIR]
       [--search-root DIR] [--threads N]
"""
import glob
import json
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]  # experiments/04r_rescoring/scripts -> repository root
sys.path.insert(0, str(HERE.parent / 'fragpipe'))
from make_fragpipe_config import PTMS  # noqa: E402  (PTM -> (mass delta, residue))

# the colleague's searches and mzML, read in place (docs/plan_experiment4r.md)
ROOT = os.environ.get('RESCORING_SOURCE')  # that folder: set RESCORING_SOURCE, or pass --source
# arm -> pipeline folder of a PTM group <site>_UNIMOD_<id>; {out} is --out-root (the models before fine-tuning are
# built there by make_initial_models.py and make_base_models.py)
ARMS = {
    'best-fit': f'{REPO}/runs/03_finetune_ptms/best-fit/{{group}}/pipeline',
    'mean': f'{REPO}/runs/03_finetune_ptms/mean/{{group}}/pipeline',
    'random': f'{REPO}/runs/03_finetune_ptms/random/{{group}}/pipeline',
    'initial-best-fit': '{out}/initial_models/best-fit/{group}/pipeline',
    'initial-mean': '{out}/initial_models/mean/{group}/pipeline',
    'initial-random': '{out}/initial_models/random/{group}/pipeline',
    'base': '{out}/initial_models/base/{group}/pipeline',
    # eighth arm (plan item 10): only the PTM token's embedding row fine-tuned
    'new-tokens-best-fit': f'{REPO}/runs/03_finetune_ptms_train_new_tokens_only/best-fit/{{group}}/pipeline',
}
STRATEGIES = list(ARMS)

UNIMOD = {
    'Ymod_Phospho': 21, 'Ymod_Nitrotyr': 354, 'Pmod_Hydroxyproline': 35,
    'Rmod_Methyl': 34, 'Rmod_Dimethyl_asymm': 36, 'Rmod_Dimethyl_symm': 36, 'Rmod_Citrullin': 7,
    'Kmod_Methyl': 34, 'Kmod_Dimethyl': 36, 'Kmod_Trimethyl': 37, 'Kmod_Acetyl': 1, 'Kmod_Formyl': 122,
    'Kmod_Propionyl': 58, 'Kmod_Butyryl': 1289, 'Kmod_Crotonyl': 1363, 'Kmod_Malonyl': 747,
    'Kmod_Succinyl': 64, 'Kmod_Glutaryl': 1848, 'Kmod_Hydroxyisobutyryl': 1849, 'Kmod_Biotinyl': 3,
    'Kmod_Ubiquitinyl': 121,
}
RESIDUE_MASS = {'Y': 163.06333, 'P': 97.05276, 'R': 156.10111, 'K': 128.09496}


def optimized_fragment_tolerance(search_dir):
    """Return (tolerance, unit) chosen by MSFragger, else the one in fragger.params."""
    for log in sorted(glob.glob(f'{search_dir}/log_*.txt'), reverse=True):
        m = re.findall(r'New fragment_mass_tolerance = ([\d.]+) (PPM|DA)', open(log).read(), re.I)
        if m:
            return float(m[-1][0]), m[-1][1].lower()
    params = open(f'{search_dir}/fragger.params').read()
    tol = float(re.search(r'^fragment_mass_tolerance = ([\d.]+)', params, re.M).group(1))
    unit = 'ppm' if re.search(r'^fragment_mass_units = (\d)', params, re.M).group(1) == '1' else 'da'
    return tol, unit


def main(analyzer, ptm, out_root, strategy='best-fit', source=ROOT, threads=1, search_root=None):
    search_root = search_root or f'{source}/fragger_results_nonspecific'
    search_dir = f'{search_root}/{analyzer}/{ptm}'
    mass, site = PTMS[ptm]
    unimod = UNIMOD[ptm]
    tag = f'{site}[{round(RESIDUE_MASS[site] + mass)}]'
    pepxmls = glob.glob(f'{search_dir}/*.pepXML')
    if not pepxmls:
        sys.exit(f'no pepXML in {search_dir} - search not finished?')
    if not any(f'modified_peptide="' in l and tag in l for l in open(pepxmls[0])):
        sys.exit(f'PTM tag {tag} not found in {pepxmls[0]}')
    tol, unit = optimized_fragment_tolerance(search_dir)
    if analyzer == 'IT' and unit == 'ppm':
        # ion trap: express MSFragger's ppm optimum in Da at m/z 1000 (e.g. 300 ppm -> 0.3 Da)
        tol, unit = round(tol / 1000, 4), 'da'

    model = ARMS[strategy].format(out=out_root, group=f'{site}_UNIMOD_{unimod}')
    if not os.path.isfile(f'{model}/model.keras'):
        sys.exit(f'no model for arm {strategy}: {model}')
    config = {
        'type': 'Rescoring',
        'tag': '',
        'numThreads': threads,  # the colleague ran 1 per job (plan item 13)
        'output': './',
        'inputs': {
            'search_results': search_dir,
            'search_results_type': 'Msfragger',
            'spectra': f'{source}/fragger_results/mzml/{analyzer}/{ptm}',
            'spectra_type': 'mzml',
            'custom_modifications': {
                'static_mods': {'C[160]': [4, 57.021464]},
                'var_mods': {'M[147]': [35, 15.994915], tag: [unimod, mass]},
            },
        },
        'models': {
            'dlomix_intensity': model,
            'irt': 'zero_irt',
        },
        'prediction_server': 'koina.wilhelmlab.org:443',
        'ssl': True,
        'massTolerance': tol,
        'unitMassTolerance': unit,
        'fdr_estimation_method': 'percolator',
        'regressionMethod': 'spline',
    }
    out_dir = f'{out_root}/{analyzer}/{ptm}/{strategy}'
    os.makedirs(out_dir, exist_ok=True)
    with open(f'{out_dir}/config.json', 'w') as f:
        json.dump(config, f, indent=2)
    print(f'{out_dir}/config.json: {tag} -> UNIMOD:{unimod}, fragment tol {tol} {unit}')


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('analyzer')
    ap.add_argument('ptm')
    ap.add_argument('--out-root', required=True, help='the rerun\'s output root, e.g. rescoring/')
    ap.add_argument('--strategy', default='best-fit', choices=STRATEGIES, help='the model arm')
    ap.add_argument('--source', default=ROOT, required=ROOT is None, help='the colleague\'s folder: searches and mzML, read only')
    ap.add_argument('--search-root', default=None, help='default: <source>/fragger_results_nonspecific')
    ap.add_argument('--threads', type=int, default=1, help='Oktoberfest numThreads')
    a = ap.parse_args()
    main(a.analyzer, a.ptm, os.path.abspath(a.out_root), a.strategy, a.source, a.threads, a.search_root)
