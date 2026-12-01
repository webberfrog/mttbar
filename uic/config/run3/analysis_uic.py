# coding: utf-8

"""
Configuration of the Run 3 m(ttbar) analysis.
"""

import os

import law
import order as od

from mtt.plotting.hist_hooks import hist_hooks

thisdir = os.path.dirname(os.path.abspath(__file__))

#
# the main analysis object
#

analysis_mtt = ana = od.Analysis(
    name="analysis_mtt",
    id=1,
)

analysis_mtt_new = ana_new = od.Analysis(
    name="new_analysis_mtt",
    id=2,
)

# analysis-global versions
ana.x.versions = {}

# files of sandboxes that might be required by remote tasks
# (used in cf.HTCondorWorkflow)
ana.x.bash_sandboxes = [
    "$CF_BASE/sandboxes/cf.sh",
    "$CF_BASE/sandboxes/venv_columnar.sh",
    # "$MTT_BASE/sandboxes/venv_columnar_tf.sh",
    "$CF_BASE/sandboxes/venv_ml_tf.sh",
]
ana_new.x.bash_sandboxes = [
    "$CF_BASE/sandboxes/cf.sh",
    "$CF_BASE/sandboxes/venv_columnar.sh",
    # "$MTT_BASE/sandboxes/venv_columnar_tf.sh",
    "$CF_BASE/sandboxes/venv_ml_tf.sh",
    "$MTT_BASE/sandboxes/venv_ml_plotting.sh",
    # SPANet - Alex
    "$MTT_BASE/sandboxes/venv_spanet.sh",
]

# cmssw sandboxes that should be bundled for remote jobs in case they are needed
ana.x.cmssw_sandboxes = [
    # "$CF_BASE/sandboxes/cmssw_default.sh",
]
ana_new.x.cmssw_sandboxes = [
    # "$CF_BASE/sandboxes/cmssw_default.sh",
]

# clear the list when cmssw bundling is disabled
if not law.util.flag_to_bool(os.getenv("MTT_BUNDLE_CMSSW", "1")):
    del ana.x.cmssw_sandboxes[:]

# config groups for conveniently looping over certain configs
# (used in wrapper_factory)
ana.x.config_groups = {}

# custom hist hooks (usable via --hist-hooks <name>); registered at the analysis level since
# multi-config tasks only ever consult analysis_inst.x.hist_hooks, not the per-config dict
ana.x.hist_hooks = hist_hooks
ana_new.x.hist_hooks = hist_hooks

#
# set up configs
# Implementing new eras - Alex
# Run 3 configs: 2022 (pre/post EE) and 2023 (pre/post BPix) from NanoAOD v12, 2024 from NanoAOD v15
#

from uic.config.run3.uic_config import add_new_config

# Implementing new eras - Alex
from cmsdb.campaigns.run3_2022_preEE_nano_v12 import campaign_run3_2022_preEE_nano_v12 as campaign_run3_2022_preEE_nano_v12  # noqa
from cmsdb.campaigns.run3_2022_postEE_nano_v12 import campaign_run3_2022_postEE_nano_v12 as campaign_run3_2022_postEE_nano_v12  # noqa
from cmsdb.campaigns.run3_2023_preBPix_nano_v12 import campaign_run3_2023_preBPix_nano_v12 as campaign_run3_2023_preBPix_nano_v12  # noqa
from cmsdb.campaigns.run3_2023_postBPix_nano_v12 import campaign_run3_2023_postBPix_nano_v12 as campaign_run3_2023_postBPix_nano_v12  # noqa
from cmsdb.campaigns.run3_2024_nano_v15 import campaign_run3_2024_nano_v15 as campaign_run3_2024_nano_v15  # noqa

# Implementing new eras - Alex
campaign_run3_2022_preEE_nano_v12.x.EE = "pre"
campaign_run3_2022_postEE_nano_v12.x.EE = "post"
campaign_run3_2023_preBPix_nano_v12.x.BPix = "pre"
campaign_run3_2023_postBPix_nano_v12.x.BPix = "post"


# Implementing new eras - Alex
def _add_config_variants(campaign, era_name: str, yy: int, part: int) -> tuple:
    """
    Add the three standard config variants (full stats, limited, medium limited) for one era.

    Config ids follow the scheme 3_YY_xP:
      3: Run 3, YY: two-digit year,
      x: 1 = full stats, 2 = limited stats (2 files), 3 = medium limited stats (10 files),
      P: 1 = pre (EE/BPix) or the only part of the year, 2 = post (EE/BPix)
    """
    base_name = f"run3_mtt_{era_name}_nano_v{campaign.x.version}"
    full = add_new_config(
        ana_new,
        campaign.copy(),
        config_name=f"{base_name}_new",
        config_id=int(f"3{yy:02d}1{part}"),
    )
    limited = add_new_config(
        ana_new,
        campaign.copy(),
        config_name=f"{base_name}_limited_new",
        config_id=int(f"3{yy:02d}2{part}"),
        limit_dataset_files=2,
    )
    medium_limited = add_new_config(
        ana_new,
        campaign.copy(),
        config_name=f"{base_name}_medium_limited_new",
        config_id=int(f"3{yy:02d}3{part}"),
        limit_dataset_files=10,
    )
    return full, limited, medium_limited


#
# 22preEE (id: 3_22_x1) and 22postEE (id: 3_22_x2)
# Implementing new eras - Alex
#

(
    config_2022_preEE_new,
    config_2022_preEE_limited_new,
    config_2022_preEE_medium_limited_new,
) = _add_config_variants(campaign_run3_2022_preEE_nano_v12, "2022_preEE", 22, 1)

(
    config_2022_postEE_new,
    config_2022_postEE_limited_new,
    config_2022_postEE_medium_limited_new,
) = _add_config_variants(campaign_run3_2022_postEE_nano_v12, "2022_postEE", 22, 2)

#
# 23preBPix (id: 3_23_x1) and 23postBPix (id: 3_23_x2)
# Implementing new eras - Alex
#

(
    config_2023_preBPix_new,
    config_2023_preBPix_limited_new,
    config_2023_preBPix_medium_limited_new,
) = _add_config_variants(campaign_run3_2023_preBPix_nano_v12, "2023_preBPix", 23, 1)

(
    config_2023_postBPix_new,
    config_2023_postBPix_limited_new,
    config_2023_postBPix_medium_limited_new,
) = _add_config_variants(campaign_run3_2023_postBPix_nano_v12, "2023_postBPix", 23, 2)

#
# 24
# id: 3_24_x1 with x in
# (1: full stats, 2: limited stats, 3: medium limited stats)
# with new config
#

# configs with full statistics
config_2024_new = add_new_config(
    ana_new,
    campaign_run3_2024_nano_v15.copy(),
    config_name="run3_mtt_2024_nano_v15_new",
    config_id=3_24_11,  # 3: Run3 24: year 1: full stat 1: 24
)

# configs with limited number of files
config_2024_limited_new = add_new_config(
    ana_new,
    campaign_run3_2024_nano_v15.copy(),
    config_name="run3_mtt_2024_nano_v15_limited_new",
    config_id=3_24_21,  # 3: Run3 24
    limit_dataset_files=2,
)

# configs with medium limited number of files
config_2024_medium_limited_new = add_new_config(
    ana_new,
    campaign_run3_2024_nano_v15.copy(),
    config_name="run3_mtt_2024_nano_v15_medium_limited_new",
    config_id=3_24_31,  # 3: Run3 24
    limit_dataset_files=10,
)
