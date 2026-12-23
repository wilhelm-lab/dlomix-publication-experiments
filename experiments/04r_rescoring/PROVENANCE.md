# Experiment 4r: provenance of the scripts

The scripts in this folder start as a copy of a colleague's MSFragger + Oktoberfest/DLOmix rescoring (paper
Figure 4), taken read-only on 2026-11-20 from `<RESCORING_SOURCE>` on the lab's GPU server (not a git
repository, so no original commit). The first commit of the authors' working repository that adds this folder holds
them as copied (this repository starts from that repository's state of 2026-12-23: `SOURCE.md`); every later commit
is an adaptation for the rerun on the dlomix 0.4.0 models (`docs/plan_experiment4r.md`).

**The one change in the provenance commit:** the colleague's home directory is replaced by the
placeholder `<COLLEAGUE_HOME>` (their Python interpreters, `miniconda3/...`) in `fragpipe/make_fragpipe_config.py`,
`launch/launch_base.sh`, `launch/launch_initial.sh`, `scripts/pipeline.py`, `scripts/postprocess.sh`,
`scripts/postprocess_figures.sh`. Nothing else differs; the checksums below are of the originals.

**Paths.** `<RESCORING_SOURCE>` stands for the colleague's folder of the searches, the mzML files and the FASTA files
(`fasta/`); the scripts read it from the environment variable `RESCORING_SOURCE` (or `--source`). The FragPipe
installation that ran the searches (FragPipe 24.0) is read from `FRAGPIPE_DIR`. Neither has a default.

Not copied: the semi-tryptic search scripts (discarded), `meta_test/` (figure variants, the RT/QC cost panel: not
rerun), `split_mzml.ipynb` and the search queue (no search is rerun), `HANDOFF.md` (read in 4R-I; its content is in
the plan's "4R-I inventory").

The code that ran is described in the plan's "4R-I inventory": Oktoberfest 0.11.1 installed editable from a clone
whose code changed during the runs, dlomix 0.3.1, Percolator 3.06.2 (the colleague's runs: all their Percolator
logs say 3.06.2; this repository's 0.4.0 rerun used Oktoberfest with `/usr/bin/percolator` 3.06.1; WP24-4, 2026-12-23).

| file | source path (under the source root) | sha256 of the original |
|---|---|---|
| `scripts/add_msfragger_features.py` | `rescoring/scripts/add_msfragger_features.py` | `48142b5bcea00a44134f3301c130ddce68ba674eb0f9455c616b42b412799c2a` |
| `scripts/compare_gain_loss.py` | `rescoring/scripts/compare_gain_loss.py` | `220922e74e7fbd1649fd6d3dcf2b40cab2031f33cda931dcbcf9a6c224176787` |
| `scripts/compare_levels.py` | `rescoring/scripts/compare_levels.py` | `dfae3fbc6bbb369b2640524f138cb09f4395b485e7e734357088b03b2b6972ca` |
| `scripts/coverage_per_pool.py` | `rescoring/scripts/coverage_per_pool.py` | `68e57da2a80c2cd65a7d43dfacdeb00a444fa23988975fb0ef2c6b173254c1e1` |
| `scripts/figure4.py` | `rescoring/scripts/figure4.py` | `42d90738144a4d72160dfcc1dee48c6f9fb357623a1ffdfcf1c46dd7961d1b51` |
| `scripts/figure4_main.py` | `rescoring/scripts/figure4_main.py` | `e9c8f98ff427fbf32c87bdedc3c6b3b3b04ae7e8f7a48452ee8d81477933c945` |
| `scripts/make_base_models.py` | `rescoring/scripts/make_base_models.py` | `208556b71e92c1ebe5389a55be92cff42a0cb39533bfbf2b7b54f07696354980` |
| `scripts/make_rescoring_config.py` | `rescoring/scripts/make_rescoring_config.py` | `1f301d622db7a6c3ead0d8abb47a1812874f9e139c5f4f2141c14e45553dc450` |
| `scripts/meta_analysis.py` | `rescoring/scripts/meta_analysis.py` | `0c5b09fbad9a2703ecc4aec94786770f102af5de7d6d0cbf91cfcbcc8d28c2c9` |
| `scripts/okt_prepare_shared.py` | `rescoring/scripts/okt_prepare_shared.py` | `cef0ec78ca36125ba430bf5dbb64463d1b77643bc68a70afad959830b9c4923e` |
| `scripts/peptides_min_psms.py` | `rescoring/scripts/peptides_min_psms.py` | `3f189630a116899fb80f12dc08e3618a525f07c2e92f5ab466e41f18b272d9b8` |
| `scripts/pipeline.py` | `rescoring/scripts/pipeline.py` | `153ec2d5b6f85d319c041751baabf6ac2b603ae970acc20aec00e2f021d29f17` |
| `scripts/plateau_test.py` | `rescoring/scripts/plateau_test.py` | `fb5c89b30a3b742f946e85c146353c46b8f03406be6db90f43d2c58029a5b417` |
| `scripts/postprocess.sh` | `rescoring/scripts/postprocess.sh` | `c6c87f792f1d7e63110df71e18aae75f250d4db3b73b7ccdbfa9a14fe968c137` |
| `scripts/postprocess_figures.sh` | `rescoring/scripts/postprocess_figures.sh` | `37de57e4b2bd36d770c37cf7a92faec73aa561b5f82bdca45870647c43dd018f` |
| `scripts/prediction_timing.py` | `rescoring/scripts/prediction_timing.py` | `240f38f5821f9d3b9baf24bde59fe001e00f62e4ac08475200589e0ec26dad35` |
| `scripts/ptm_sa_response.py` | `rescoring/scripts/ptm_sa_response.py` | `b8beb7e2c334c3723ba056a8f70a8ac62802459b1b5f130c474c752b9af7f192` |
| `scripts/ram_summary.py` | `rescoring/scripts/ram_summary.py` | `4a3e7d317266dc3c1814d595a3a846e5202152a72dfa29477cc1b2cb8b8b3fde` |
| `scripts/rt_qc_by_group.py` | `rescoring/scripts/rt_qc_by_group.py` | `abc1862f2cdde22e5cb66f15dbdae973bd5dfeca348fd6b46ec982d27b06eeb0` |
| `scripts/rt_qc_sa.py` | `rescoring/scripts/rt_qc_sa.py` | `1d1f38032ba9a72f2724eed55ffaad112b32feee7d100126e543f1baaf874b29` |
| `scripts/run_msfragger_percolator.py` | `rescoring/scripts/run_msfragger_percolator.py` | `f72d489e4c7d1fd691313ae671aca4921f2e50643caa85090ae0af18748afbee` |
| `scripts/sa_limit.py` | `rescoring/scripts/sa_limit.py` | `56c7a8b10d3fa9689d1e1a220af73d1f9a3ce2773d6dc07ae297f9e84c023335` |
| `scripts/sa_saturation.py` | `rescoring/scripts/sa_saturation.py` | `f13aec01d2619915ee9dcf7c9cfdc0368b1b52b928232786cbb876ce40da90f3` |
| `fragpipe/make_fragpipe_config.py` | `fragger_results/scripts/make_fragpipe_config.py` | `1a19b22656018eaf2dc588fa549165a5a398562f72790367d6ba94a2b07b519c` |
| `launch/launch_base.sh` | `rescoring_nonspecific/launch_base.sh` | `71eed8ba6cc04b002f57faf2ded9c454998879ae26c1552c1c843b80f00f82ef` |
| `launch/launch_initial.sh` | `rescoring_nonspecific/launch_initial.sh` | `08923d625295c82ad57c87943b477c9bcead9ee5ce60bdc169416c49e6671fc7` |
