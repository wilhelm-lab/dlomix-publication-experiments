"""Create FragPipe workflow + manifest for one PTM x analyzer search.
usage: python make_fragpipe_config.py <PTM key, e.g. Ymod_Phospho> <OT|IT> [semi|nonspecific]
nonspecific writes to fragger_results_nonspecific/ (both termini free, otherwise identical settings)"""
import sys, os, glob

FP = os.environ.get('FRAGPIPE_DIR')  # the FragPipe 24.0 installation
RES = f"{os.environ.get('RESCORING_SOURCE')}/fragger_results"  # the folder of the searches and mzML
TEMPLATE = f'{FP}/workflows/Nonspecific-HLA.workflow'
DB = f'{RES}/database/merged_target_decoys.fasta.fas'

# Unimod monoisotopic mass deltas and target residue per PTM pool
PTMS = {
    'Ymod_Phospho':            (79.966331, 'Y'),
    'Ymod_Nitrotyr':           (44.985078, 'Y'),
    'Pmod_Hydroxyproline':     (15.994915, 'P'),
    'Rmod_Methyl':             (14.015650, 'R'),
    'Rmod_Dimethyl_asymm':     (28.031300, 'R'),
    'Rmod_Dimethyl_symm':      (28.031300, 'R'),
    'Rmod_Citrullin':          (0.984016,  'R'),
    'Kmod_Methyl':             (14.015650, 'K'),
    'Kmod_Dimethyl':           (28.031300, 'K'),
    'Kmod_Trimethyl':          (42.046950, 'K'),
    'Kmod_Acetyl':             (42.010565, 'K'),
    'Kmod_Formyl':             (27.994915, 'K'),
    'Kmod_Propionyl':          (56.026215, 'K'),
    'Kmod_Butyryl':            (70.041865, 'K'),
    'Kmod_Crotonyl':           (68.026215, 'K'),
    'Kmod_Malonyl':            (86.000394, 'K'),
    'Kmod_Succinyl':           (100.016044, 'K'),
    'Kmod_Glutaryl':           (114.031694, 'K'),
    'Kmod_Hydroxyisobutyryl':  (86.036779, 'K'),
    'Kmod_Biotinyl':           (226.077598, 'K'),
    'Kmod_Ubiquitinyl':        (114.042927, 'K'),
}

FRAG_TOL = {'OT': ('20', '1'),   # 20 ppm
            'IT': ('0.35', '0')}  # 0.35 Da

def main(ptm, analyzer, mode='semi'):
    mass, site = PTMS[ptm]
    outdir = f'{RES}/{analyzer}/{ptm}' if mode == 'semi' else f'{RES}_nonspecific/{analyzer}/{ptm}'
    os.makedirs(outdir, exist_ok=True)

    var_mods = (f'15.9949,M,true,3; {mass},{site},true,3; '
                + '; '.join(f'0.0,site_{i:02d},false,1' for i in range(3, 17)))
    tol, unit = FRAG_TOL[analyzer]
    overrides = {
        # database / tools
        'database.db-path': DB,
        'database.decoy-tag': 'rev_',
        'fragpipe-config.bin-python': '<COLLEAGUE_HOME>/miniconda3/envs/new_oktoberfest/bin/python',
        # enzyme: semi-tryptic with free N-term only (C-term must be K/R); length and missed
        # cleavages from fasta/expected sequences.csv (base sequences: 7-20 aa, max 2 missed cleavages)
        'msfragger.search_enzyme_name_1': 'stricttrypsin',
        'msfragger.misc.fragger.enzyme-dropdown-1': 'stricttrypsin',
        'msfragger.search_enzyme_cut_1': 'KR',
        'msfragger.search_enzyme_nocut_1': '',
        'msfragger.search_enzyme_sense_1': 'C',
        'msfragger.num_enzyme_termini': '3',  # N-term semi-enzymatic
        'msfragger.allowed_missed_cleavage_1': '2',
        'msfragger.digest_min_length': '7',
        'msfragger.digest_max_length': '20',
        'msfragger.misc.fragger.digest-mass-lo': '500',
        'msfragger.misc.fragger.digest-mass-hi': '5000',
        'msfragger.misc.slice-db': '1',
        # mods
        'msfragger.table.var-mods': var_mods,
        'msfragger.table.fix-mods': open(TEMPLATE).read().split('msfragger.table.fix-mods=')[1].split('\n')[0]
                                    .replace('57.02146,C (cysteine),false', '57.02146,C (cysteine),true'),
        'msfragger.max_variable_mods_per_peptide': '3',
        'msfragger.calibrate_mass': '1',  # mass calibration only, no parameter optimization
        # tolerances / spectrum processing (as in reference fragger.params)
        'msfragger.fragment_mass_tolerance': tol,
        'msfragger.fragment_mass_units': unit,
        'msfragger.precursor_true_tolerance': '20',
        'msfragger.isotope_error': '0/1/2',
        'msfragger.use_topN_peaks': '150',
        'msfragger.minimum_ratio': '0.01',
        'msfragger.write_calibrated_mzml': 'false',
        # downstream: no MSBooster, no quant, Percolator + 1% FDR
        'msbooster.run-msbooster': 'false',
        'msbooster.predict-rt': 'false',
        'msbooster.predict-spectra': 'false',
        'ionquant.run-ionquant': 'false',
        'percolator.run-percolator': 'true',
        'percolator.keep-tsv-files': 'true',
        # no protein inference: 1% PSM and 1% peptide FDR only
        'protein-prophet.run-protein-prophet': 'false',
        'phi-report.dont-use-prot-proph-file': 'true',
        'phi-report.filter': '--psm 0.01 --pep 0.01',
        'workflow.threads': '38',
        'workflow.ram': '200',
    }

    if mode == 'nonspecific':
        # fully non-specific: both peptide termini free, same length range (7-20)
        overrides.update({
            'msfragger.search_enzyme_name_1': 'nonspecific',
            'msfragger.misc.fragger.enzyme-dropdown-1': 'nonspecific',
            'msfragger.search_enzyme_cut_1': '@',
            'msfragger.search_enzyme_nocut_1': '',
            'msfragger.num_enzyme_termini': '0',
        })

    lines, seen = [], set()
    for line in open(TEMPLATE):
        line = line.rstrip('\r\n')
        key = line.split('=', 1)[0]
        if not line.startswith('#') and key in overrides:
            line = f'{key}={overrides[key]}'
            seen.add(key)
        lines.append(line)
    lines += [f'{k}={v}' for k, v in overrides.items() if k not in seen]
    with open(f'{outdir}/fragpipe.workflow', 'w') as f:
        f.write('\n'.join(lines) + '\n')

    mzmls = sorted(f for f in glob.glob(f'{RES}/mzml/{analyzer}/{ptm}/*.mzML'))
    with open(f'{outdir}/fragpipe-files.fp-manifest', 'w') as f:
        for m in mzmls:
            f.write(f'{m}\t\t\tDDA\n')
    print(f'{outdir}: {len(mzmls)} mzML files')

if __name__ == '__main__':
    if not (FP and os.environ.get('RESCORING_SOURCE')):
        sys.exit('set FRAGPIPE_DIR and RESCORING_SOURCE')
    main(*sys.argv[1:4])  # <PTM> <OT|IT> [semi|nonspecific]
