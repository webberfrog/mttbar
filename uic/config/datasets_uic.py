# coding: utf-8

"""
Configuration of datasets for the m(ttbar) analysis.
"""

from __future__ import annotations

import itertools

import order as od

from mtt.util import print_log_msg

# Implementing new eras - Alex
import law
logger = law.logger.get_logger(__name__)


def data_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds data datasets to the config based on the run number and campaign tag.
    """
    if config.campaign.x.run == 2:
        config.x.data_streams = [
            "mu",
            "e",
            "pho",
        ]
    elif config.campaign.x.run == 3:
        config.x.data_streams = [
            "mu",
            "egamma",
        ]
    else:
        raise ValueError(f"Unsupported run number: {config.campaign.x.run}")

    data_eras = {
        "2017": list("cdef"),
        "2022preEE": list("cd"),
        "2022postEE": list("efg"),
        "2023preBPix": ["c1", "c2", "c3", "c4"],
        "2023postBPix": ["d1", "d2"],
        "2024": list("cdefghi"),
    }[config.x.cpn_tag]

    data_datasets = [
        f"data_{stream}_{era}"
        for era in data_eras
        for stream in config.x.data_streams
    ]

    for dataset in data_datasets:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))

        ds.add_tag("is_data")

        # Implementing new eras - Alex
        # 2022 C and D share one data JEC set (Summer22_22Sep2023_RunCD_V3_DATA); without this columnflow
        # would build "RunC"/"RunD" from the dataset era, which does not exist in jet_jerc.json.gz
        if config.x.cpn_tag == "2022preEE":
            ds.x.jec_era = "RunCD"

        if ds.name.startswith("data_mu"):
            ds.add_tag("is_mu_data")
        if ds.name.startswith("data_e"):
            ds.add_tag({"is_e_data", "is_egamma_data"})
        if ds.name.startswith("data_pho"):
            ds.add_tag({"is_pho_data", "is_egamma_data"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(data_datasets)} data datasets.", log)


def data_fail_lepton_jet_2d_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds a "shadow" copy of each muon data dataset, to be used as a data-driven QCD template: the
    shadow reads the same files as its original, but the selector inverts the lepton-jet 2D cut
    for it (see the tag below), so it only keeps the events that FAIL the cut. Needs the process
    *data_fail_lepton_jet_2d* to be in the config already, and the original data datasets.

    The shadows are flagged as data (selection and weights follow the data path: no generator
    weights, JSON filter, trigger veto) but belong to a non-data process, so plots stack them like
    MC. Only muon streams are copied: no high-pt electron event fails the 2D cut, and an empty
    dataset crashes cf.ProduceColumns.
    """
    process = config.get_process("data_fail_lepton_jet_2d")

    # materialize first, as the loop below adds datasets to the config
    originals = [ds for ds in config.datasets if ds.has_tag("is_mu_data")]

    for orig in originals:
        info = orig.info["nominal"]

        # not starting with "data_mu"/"data_e", so that the "data" dataset group and the stream
        # tags of data_datasets do not pick the shadow up
        name = f"data_fail_lepton_jet_2d_{orig.name[len('data_'):]}"

        ds = config.add_dataset(
            name=name,
            id=orig.id + 500_000_000,
            is_data=True,
            processes=[process],
            keys=list(info.keys),
            n_files=info.n_files,
            n_events=info.n_events,
            aux=dict(orig.aux),
        )

        # keep the original tags (is_data, is_mu_data): data_trigger_veto needs the stream tag
        ds.add_tag(set(orig.tags) | {"is_data_fail_lepton_jet_2d"})

        if limit_dataset_files:
            for ds_info in ds.info.values():
                ds_info.n_files = min(ds_info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(originals)} data_fail_lepton_jet_2d datasets.", log)


def dy_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds DY+jets datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    datasets = {
        2: {
            "2017": [
                "dy_m50toinf_ht70to100_madgraph",
                "dy_m50toinf_ht100to200_madgraph",
                "dy_m50toinf_ht200to400_madgraph",
                "dy_m50toinf_ht400to600_madgraph",
                "dy_m50toinf_ht600to800_madgraph",
                "dy_m50toinf_ht800to1200_madgraph",
                "dy_m50toinf_ht1200to2500_madgraph",
                "dy_m50toinf_ht2500toinf_madgraph",
            ],
        },
        3: {
            # Implementing new eras - Alex
            # LO jet-multiplicity binned DY (madgraph), available in all 2022/2023 v12 campaigns
            # (HT-binned samples are incomplete in v12, e.g. missing in 2022preEE)
            "2022preEE": [
                "dy_m50toinf_1j_madgraph",
                "dy_m50toinf_2j_madgraph",
                "dy_m50toinf_3j_madgraph",
                "dy_m50toinf_4j_madgraph",
            ],
            "2022postEE": [
                "dy_m50toinf_1j_madgraph",
                "dy_m50toinf_2j_madgraph",
                "dy_m50toinf_3j_madgraph",
                "dy_m50toinf_4j_madgraph",
            ],
            "2023preBPix": [
                "dy_m50toinf_1j_madgraph",
                "dy_m50toinf_2j_madgraph",
                "dy_m50toinf_3j_madgraph",
                "dy_m50toinf_4j_madgraph",
            ],
            "2023postBPix": [
                "dy_m50toinf_1j_madgraph",
                "dy_m50toinf_2j_madgraph",
                "dy_m50toinf_3j_madgraph",
                "dy_m50toinf_4j_madgraph",
            ],
            "2024": [
                # no HT-binned samples available yet, but in production chain -> to be checked!
                # https://cms-pdmv-prod.web.cern.ch/grasp/samples?campaign=RunIII2024Summer24*GS&dataset=DYto2*-4J # noqa
                # using LO samples binned in lepton flavor
                "dy_4j_mumu_m50toinf_madgraph",
                "dy_4j_ee_m50toinf_madgraph",
                # "dy_4j_tautau_m50toinf_madgraph",
            ],
        },
    }

    try:
        datasets_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"DY - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in datasets_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_dy", "is_v_jets", "is_z_jets"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(datasets_list)} DY datasets.", log)


def w_lnu_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds W+jets datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    datasets = {
        2: {
            "2017": [
                "w_lnu_ht70to100_madgraph",
                "w_lnu_ht100to200_madgraph",
                "w_lnu_ht200to400_madgraph",
                "w_lnu_ht400to600_madgraph",
                "w_lnu_ht600to800_madgraph",
                "w_lnu_ht800to1200_madgraph",
                "w_lnu_ht1200to2500_madgraph",
                "w_lnu_ht2500toinf_madgraph",
            ],
        },
        3: {
            # Implementing new eras - Alex
            # no LO / HT-binned W+jets in the v12 campaigns: only the inclusive NLO sample is available
            # (the 2023 jet-binned NLO samples are commented out in cmsdb since their processes are missing)
            "2022preEE": [
                "w_lnu_amcatnlo",
            ],
            "2022postEE": [
                "w_lnu_amcatnlo",
            ],
            "2023preBPix": [
                "w_lnu_amcatnlo",
            ],
            "2023postBPix": [
                "w_lnu_amcatnlo",
            ],
            "2024": [
                # no HT-binned samples available yet, but in production chain -> to be checked!
                # https://cms-pdmv-prod.web.cern.ch/grasp/samples?campaign=RunIII2024Summer24*GS&dataset=WtoLNu-4Jets_Bin-HT  # noqa
                # # NLO samples: have very little stats in our phasespace -> use LO samples
                # "w_lnu_1j_pt40to100_amcatnlo",
                # "w_lnu_1j_pt100to200_amcatnlo",
                # "w_lnu_1j_pt200to400_amcatnlo",
                # "w_lnu_1j_pt400to600_amcatnlo",
                # "w_lnu_1j_pt600toinf_amcatnlo",
                # "w_lnu_2j_pt40to100_amcatnlo",
                # "w_lnu_2j_pt100to200_amcatnlo",
                # "w_lnu_2j_pt200to400_amcatnlo",
                # "w_lnu_2j_pt400to600_amcatnlo",
                # "w_lnu_2j_pt600toinf_amcatnlo",
                # LO samples binned in jet multiplicity only
                "w_lnu_1j_madgraph",
                "w_lnu_2j_madgraph",
                "w_lnu_3j_madgraph",
                "w_lnu_4j_madgraph",
            ],
        },
    }
    try:
        datasets_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"W+jets - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in datasets_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_w_lnu", "is_v_jets", "is_w_jets"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(datasets_list)} W+jets datasets.", log)


def vv_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds diboson datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag
    diboson_names = [
        "ww_pythia",
        "wz_pythia",
        "zz_pythia",
    ]
    datasets = {
        2: {
            "2017": diboson_names,
        },
        3: {
            "2022preEE": diboson_names,
            "2022postEE": diboson_names,
            "2023preBPix": diboson_names,
            "2023postBPix": diboson_names,
            "2024": diboson_names,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"Diboson - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_vv", "is_diboson"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} diboson datasets.", log)


def tt_sl_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds ttbar_sl datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag
    tt_names = [
        "tt_sl_powheg",
    ]
    datasets = {
        2: {
            "2017": tt_names,
        },
        3: {
            "2022preEE": tt_names,
            "2022postEE": tt_names,
            "2023preBPix": tt_names,
            "2023postBPix": tt_names,
            "2024": tt_names,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"TTbar - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"has_top", "has_ttbar", "is_sm_ttbar"})
        if ds.name.startswith("tt_sl"):
            ds.add_tag("has_memory_intensive_reco")

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} ttbar datasets.", log)

def tt_dl_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds ttbar_sl datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag
    tt_names = [
        "tt_dl_powheg",
    ]
    datasets = {
        2: {
            "2017": tt_names,
        },
        3: {
            "2022preEE": tt_names,
            "2022postEE": tt_names,
            "2023preBPix": tt_names,
            "2023postBPix": tt_names,
            "2024": tt_names,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"TTbar - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"has_top", "has_ttbar", "is_sm_ttbar"})
        if ds.name.startswith("tt_sl"):
            ds.add_tag("has_memory_intensive_reco")

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} ttbar datasets.", log)

def tt_fh_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds ttbar_sl datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag
    tt_names = [
        "tt_fh_powheg",
    ]
    datasets = {
        2: {
            "2017": tt_names,
        },
        3: {
            "2022preEE": tt_names,
            "2022postEE": tt_names,
            "2023preBPix": tt_names,
            "2023postBPix": tt_names,
            "2024": tt_names,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"TTbar - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"has_top", "has_ttbar", "is_sm_ttbar"})
        if ds.name.startswith("tt_sl"):
            ds.add_tag("has_memory_intensive_reco")

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} ttbar datasets.", log)


def st_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds single top datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    datasets = {
        2: {
            "2017": [
                "st_schannel_lep_4f_amcatnlo",
                "st_schannel_had_4f_amcatnlo",
                "st_tchannel_t_4f_powheg",
                "st_tchannel_tbar_4f_powheg",
                "st_twchannel_t_powheg",
                "st_twchannel_tbar_powheg",
            ],
        },
        3: {
            "2022preEE": [
                "st_tchannel_t_4f_powheg",
                "st_tchannel_tbar_4f_powheg",
                "st_twchannel_t_sl_powheg",
                "st_twchannel_tbar_sl_powheg",
                "st_twchannel_t_dl_powheg",
                "st_twchannel_tbar_dl_powheg",
                "st_twchannel_t_fh_powheg",
                "st_twchannel_tbar_fh_powheg",
            ],
            "2022postEE": [
                "st_tchannel_t_4f_powheg",
                "st_tchannel_tbar_4f_powheg",
                "st_twchannel_t_sl_powheg",
                "st_twchannel_tbar_sl_powheg",
                "st_twchannel_t_dl_powheg",
                "st_twchannel_tbar_dl_powheg",
                "st_twchannel_t_fh_powheg",
                "st_twchannel_tbar_fh_powheg",
            ],
            "2023preBPix": [
                "st_tchannel_t_4f_powheg",
                "st_tchannel_tbar_4f_powheg",
                "st_twchannel_t_sl_powheg",
                "st_twchannel_tbar_sl_powheg",
                "st_twchannel_t_dl_powheg",
                "st_twchannel_tbar_dl_powheg",
                "st_twchannel_t_fh_powheg",
                "st_twchannel_tbar_fh_powheg",
            ],
            "2023postBPix": [
                "st_tchannel_t_4f_powheg",
                "st_tchannel_tbar_4f_powheg",
                "st_twchannel_t_sl_powheg",
                "st_twchannel_tbar_sl_powheg",
                "st_twchannel_t_dl_powheg",
                "st_twchannel_tbar_dl_powheg",
                "st_twchannel_t_fh_powheg",
                "st_twchannel_tbar_fh_powheg",
            ],
            "2024": [
                # t channel
                # "st_tchannel_t_had_4f_powheg",  # FIXME one broken file stuck at CalibrateEvents?
                "st_tchannel_tbar_had_4f_powheg",
                "st_tchannel_t_lep_4f_powheg",
                "st_tchannel_tbar_lep_4f_powheg",
                # tW channel
                "st_twchannel_t_sl_powheg",
                "st_twchannel_tbar_sl_powheg",
                "st_twchannel_t_dl_powheg",
                "st_twchannel_tbar_dl_powheg",
                "st_twchannel_t_fh_powheg",
                "st_twchannel_tbar_fh_powheg",
            ],
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"Single Top - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag("has_top")

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} single top datasets.", log)


def qcd_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds QCD datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    datasets = {
        2: {
            "2017": [
                "qcd_ht50to100_madgraph",
                "qcd_ht100to200_madgraph",
                "qcd_ht200to300_madgraph",
                "qcd_ht300to500_madgraph",
                "qcd_ht500to700_madgraph",
                "qcd_ht700to1000_madgraph",
                "qcd_ht1000to1500_madgraph",
                "qcd_ht1500to2000_madgraph",
                "qcd_ht2000toinf_madgraph",
            ],
        },
        3: {
            # Implementing new eras - Alex
            # no HT-binned madgraph QCD in the v12 campaigns -> use muon-/EM-/bcToE-enriched pythia samples
            # FIXME: mu- and EM-enriched samples overlap in phase space; they should be assigned to the
            # muon / electron channel respectively (tags is_qcd_mu / is_qcd_em are set below for this)
            "2022preEE": [
                "qcd_mu_pt15to20_pythia",
                "qcd_mu_pt20to30_pythia",
                "qcd_mu_pt30to50_pythia",
                "qcd_mu_pt50to80_pythia",
                "qcd_mu_pt80to120_pythia",
                "qcd_mu_pt120to170_pythia",
                "qcd_mu_pt170to300_pythia",
                "qcd_mu_pt300to470_pythia",
                "qcd_mu_pt470to600_pythia",
                "qcd_mu_pt600to800_pythia",
                "qcd_mu_pt800to1000_pythia",
                "qcd_mu_pt1000toinf_pythia",
                "qcd_em_pt10to30_pythia",
                "qcd_em_pt30to50_pythia",
                "qcd_em_pt50to80_pythia",
                "qcd_em_pt80to120_pythia",
                "qcd_em_pt120to170_pythia",
                "qcd_em_pt170to300_pythia",
                "qcd_em_pt300toinf_pythia",
            ],
            "2022postEE": [
                "qcd_mu_pt15to20_pythia",
                "qcd_mu_pt20to30_pythia",
                "qcd_mu_pt30to50_pythia",
                "qcd_mu_pt50to80_pythia",
                "qcd_mu_pt80to120_pythia",
                "qcd_mu_pt120to170_pythia",
                "qcd_mu_pt170to300_pythia",
                "qcd_mu_pt300to470_pythia",
                "qcd_mu_pt470to600_pythia",
                "qcd_mu_pt600to800_pythia",
                "qcd_mu_pt800to1000_pythia",
                "qcd_mu_pt1000toinf_pythia",
                "qcd_em_pt10to30_pythia",
                "qcd_em_pt30to50_pythia",
                "qcd_em_pt50to80_pythia",
                "qcd_em_pt80to120_pythia",
                "qcd_em_pt120to170_pythia",
                "qcd_em_pt170to300_pythia",
                "qcd_em_pt300toinf_pythia",
            ],
            "2023preBPix": [
                "qcd_mu_pt15to20_pythia",
                "qcd_mu_pt20to30_pythia",
                "qcd_mu_pt30to50_pythia",
                "qcd_mu_pt50to80_pythia",
                "qcd_mu_pt80to120_pythia",
                "qcd_mu_pt120to170_pythia",
                "qcd_mu_pt170to300_pythia",
                "qcd_mu_pt300to470_pythia",
                "qcd_mu_pt470to600_pythia",
                "qcd_mu_pt600to800_pythia",
                "qcd_mu_pt800to1000_pythia",
                "qcd_mu_pt1000toinf_pythia",
                "qcd_em_pt10to30_pythia",
                "qcd_em_pt30to50_pythia",
                "qcd_em_pt50to80_pythia",
                "qcd_em_pt80to120_pythia",
                "qcd_em_pt120to170_pythia",
                "qcd_em_pt170to300_pythia",
                "qcd_em_pt300toinf_pythia",
                "qcd_bctoe_pt15to20_pythia",
                "qcd_bctoe_pt20to30_pythia",
                "qcd_bctoe_pt30to80_pythia",
                "qcd_bctoe_pt80to170_pythia",
                "qcd_bctoe_pt170to250_pythia",
                "qcd_bctoe_pt250toinf_pythia",
            ],
            "2023postBPix": [
                "qcd_mu_pt15to20_pythia",
                "qcd_mu_pt20to30_pythia",
                "qcd_mu_pt30to50_pythia",
                "qcd_mu_pt50to80_pythia",
                "qcd_mu_pt80to120_pythia",
                "qcd_mu_pt120to170_pythia",
                "qcd_mu_pt170to300_pythia",
                "qcd_mu_pt300to470_pythia",
                "qcd_mu_pt470to600_pythia",
                "qcd_mu_pt600to800_pythia",
                "qcd_mu_pt800to1000_pythia",
                "qcd_mu_pt1000toinf_pythia",
                "qcd_em_pt10to30_pythia",
                "qcd_em_pt20to30_pythia",
                "qcd_em_pt30to50_pythia",
                "qcd_em_pt50to80_pythia",
                "qcd_em_pt80to120_pythia",
                "qcd_em_pt120to170_pythia",
                "qcd_em_pt170to300_pythia",
                "qcd_em_pt300toinf_pythia",
                "qcd_bctoe_pt15to20_pythia",
                "qcd_bctoe_pt20to30_pythia",
                "qcd_bctoe_pt30to80_pythia",
                "qcd_bctoe_pt80to170_pythia",
                "qcd_bctoe_pt170to250_pythia",
                "qcd_bctoe_pt250toinf_pythia",
            ],
            "2024": [
                # "qcd_ht40to70_madgraph",  # FIXME empty after selection (lim. config)
                # "qcd_ht70to100_madgraph",  # FIXME empty after selection (lim. config)
                # "qcd_ht100to200_madgraph",  # FIXME empty after selection (lim. config)
                "qcd_ht200to400_madgraph",
                "qcd_ht400to600_madgraph",
                "qcd_ht600to800_madgraph",
                "qcd_ht800to1000_madgraph",
                "qcd_ht1000to1200_madgraph",
                "qcd_ht1200to1500_madgraph",
                "qcd_ht1500to2000_madgraph",
                "qcd_ht2000toinf_madgraph",
            ],
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"QCD - Unsupported run/tag combination: run={run}, tag={tag}")

    # Implementing new eras - Alex
    # skip QCD datasets whose processes have no cross section at the campaign energy in cmsdb (several
    # enriched pythia bins in Run 3 v12, all EM/bcToE-enriched ones), since normalization would fail;
    # add the values to MISSING_XSECS_13P6 in uic_config.py to re-enable them
    from uic.config.run3.uic_config import MISSING_XSECS_13P6
    ecm = config.campaign.ecm
    skipped = []
    for dataset in list(dataset_list):
        dataset_inst = config.campaign.get_dataset(dataset)
        if any(
            proc.xsecs.get(ecm, None) is None and proc.name not in MISSING_XSECS_13P6
            for proc in dataset_inst.processes
        ):
            skipped.append(dataset)
    if skipped:
        logger.warning(
            f"config {config.name}: skipping QCD datasets without {ecm} TeV cross section: {', '.join(skipped)}",
        )
        dataset_list = [d for d in dataset_list if d not in skipped]

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag("is_qcd")
        # Implementing new eras - Alex
        if ds.name.startswith("qcd_mu_"):
            ds.add_tag("is_qcd_mu")
        elif ds.name.startswith(("qcd_em_", "qcd_bctoe_")):
            ds.add_tag("is_qcd_em")

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} QCD datasets.", log)


def zprime_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds Z' datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    masses = [
        400,
        500,
        600,
        700,
        800,
        900,
        1000,
        1200,
        1400,
        1600,
        1800,
        2000,
        2500,
        3000,
        3500,
        4000,
        4500,
        5000,
        6000,
        7000,
        8000,
        9000,
    ]
    widths = [
        0.01,
        0.10,
        0.30,
    ]
    zprime_datasets = [
        f"zprime_tt_m{mass}_w{int(mass*width)}_madgraph"
        for mass, width in itertools.product(masses, widths)
    ]
    datasets = {
        2: {
            "2017": zprime_datasets,
        },
        3: {
            # FIXME add datasets when available
            "2022preEE": [],
            "2022postEE": [],
            "2023preBPix": [
                "zprime_tt_m500_w5_madgraph",
                "zprime_tt_m500_w50_madgraph",
                "zprime_tt_m500_w150_madgraph",
                "zprime_tt_m1000_w10_madgraph",
                "zprime_tt_m1000_w100_madgraph",
                "zprime_tt_m1000_w300_madgraph",
                "zprime_tt_m1600_w16_madgraph",
                "zprime_tt_m1800_w180_madgraph",
                "zprime_tt_m5000_w50_madgraph",
                "zprime_tt_m5000_w500_madgraph",
                "zprime_tt_m5000_w1500_madgraph",
                "zprime_tt_m6000_w600_madgraph",
                "zprime_tt_m8000_w2400_madgraph",
            ],
            "2023postBPix": [
                "zprime_tt_m500_w5_madgraph",
                "zprime_tt_m500_w50_madgraph",
                "zprime_tt_m500_w150_madgraph",
                "zprime_tt_m1000_w10_madgraph",
                "zprime_tt_m1000_w100_madgraph",
                "zprime_tt_m1000_w300_madgraph",
                "zprime_tt_m5000_w50_madgraph",
                "zprime_tt_m5000_w500_madgraph",
                "zprime_tt_m5000_w1500_madgraph",
                "zprime_tt_m7000_w2100_madgraph",
            ],
            "2024": [
                # 1% width samples
                "zprime_tt_m500_w5_madgraph",
                "zprime_tt_m4000_w40_madgraph",
                "zprime_tt_m4500_w45_madgraph",
                "zprime_tt_m7000_w70_madgraph",
                # 10% width samples
                # "zprime_tt_m2000_w200_madgraph",
                "zprime_tt_m8000_w800_madgraph",
                # 30% width samples
                "zprime_tt_m5000_w1500_madgraph",
            ],
        },
    }

    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"Z' - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_zprime", "has_top", "has_ttbar", "is_mtt_signal"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} Z' datasets.", log)


def hpseudo_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds hpseudo datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    masses = [
        365,
        400,
        500,
        600,
        800,
        1000,
    ]
    widths = [
        0.025,
        0.1,
        0.25,
    ]
    interference = [
        "res",  # resonant
        "int",  # interference
    ]

    hpseudo_datasets = [
        f"hpseudo_tt_sl_m{mass}_w{str(width*mass).replace('.', 'p')}_{intf}_madgraph"
        for mass, width, intf in itertools.product(masses, widths, interference)
    ]
    datasets = {
        2: {
            "2017": hpseudo_datasets,
        },
        3: {
            "2022preEE": hpseudo_datasets,
            "2022postEE": hpseudo_datasets,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"Hpseudo - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_hpseudo", "has_top", "has_ttbar", "is_mtt_signal"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} hpseudo datasets.", log)


def hscalar_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Adds hscalar datasets to the config based on the run number and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    masses = [
        365,
        400,
        500,
        600,
        800,
        1000,
    ]
    widths = [
        0.025,
        0.1,
        0.25,
    ]
    interference = [
        "res",  # resonant
        "int",  # interference
    ]

    hscalar_datasets = [
        f"hscalar_tt_sl_m{mass}_w{str(width*mass).replace('.', 'p')}_{intf}_madgraph"
        for mass, width, intf in itertools.product(masses, widths, interference)
    ]

    datasets = {
        2: {
            "2017": hscalar_datasets,
        },
        3: {
            "2022preEE": hscalar_datasets,
            "2022postEE": hscalar_datasets,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"Hscalar - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_hscalar", "has_top", "has_ttbar", "is_mtt_signal"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)

    print_log_msg(f"Added {len(dataset_list)} hscalar datasets.", log)


def rsgluon_datasets(
        config: od.Config,
        limit_dataset_files: int | None = None,
        log: bool = False,
) -> None:
    """
    Returns a list with dataset names for signal RS gluon datasets
    depending on the run and campaign tag.
    """
    run = config.campaign.x.run
    tag = config.x.cpn_tag

    masses = [
        500,
        1000,
        1500,
        2000,
        2500,
        3000,
        3500,
        4000,
        4500,
        5000,
        5500,
        6000,
    ]

    rsgluon_datasets = [
        f"rsgluon_tt_m{mass}_pythia"
        for mass in masses
    ]

    datasets = {
        2: {
            "2017": rsgluon_datasets,
        },
        3: {
            "2022preEE": rsgluon_datasets,
            "2022postEE": rsgluon_datasets,
        },
    }
    try:
        dataset_list = datasets[run][tag]
    except KeyError:
        raise ValueError(f"RSGluon - Unsupported run/tag combination: run={run}, tag={tag}")

    for dataset in dataset_list:
        ds = config.add_dataset(config.campaign.get_dataset(dataset))
        ds.add_tag({"is_rsgluon", "has_top", "has_ttbar", "is_mtt_signal"})

        if limit_dataset_files:
            for info in ds.info.values():
                info.n_files = min(info.n_files, limit_dataset_files)
