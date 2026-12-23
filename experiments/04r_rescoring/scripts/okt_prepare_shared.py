"""Run only the model-independent Oktoberfest steps (search-result conversion + spectrum annotation) for one search.

Outputs msms/, proc/preprocessing_search.done and data/<file>.mzml.hdf5 in the config's output directory, which
the per-model rescoring runs copy instead of recomputing. Writes prep.done when finished.

usage: python okt_prepare_shared.py <config.json>
"""
import sys
from pathlib import Path

from oktoberfest import preprocessing as pp
from oktoberfest import runner
from oktoberfest.utils import Config

config = Config()
config.read(sys.argv[1])
config.check()
spectra_files = pp.list_spectra(input_dir=config.spectra, input_format=config.spectra_type)
(config.output / "proc").mkdir(parents=True, exist_ok=True)
spectra_files = runner._preprocess(spectra_files, config)
for spectra_file in spectra_files:
    runner._annotate_and_get_library(spectra_file, config)
(Path(config.output) / "prep.done").write_text("\n".join(str(f) for f in spectra_files) + "\n")
