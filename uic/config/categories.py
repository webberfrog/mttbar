# coding: utf-8

"""
Definition of categories.

Categories are assigned a unique integer ID according to a fixed numbering
scheme, with digits/groups of digits indicating the different category groups:

                   lowest digit
                              |
    +---+---+---+---+---+---+---+
    | D | D | B | B | X | T | C |
    +---+---+---+---+---+---+---+

    C = channel       (1: electron [1e], 2: muon [1m])
    T = top-tag       (1: no top-tag [0t], 2: one top-tag [1t])
    X = chi2 cut      (1: pass [chi2pass], 2: fail [chi2fail])
    B = other binning (e.g. abs(cos(theta*)) a.k.a. 'acts')
    D = DNN category

Category groups are defined at different stages in the workflow:

    C, T: added after selection
    X, B: added after production
    D:    added after machine learning step

A digit group consisting entirely of zeroes ('0') represents the inclusive
category for the corresponding category group, i.e. no selection from that
group is applied.

This scheme encodes child/parent relations into the ID, making it easy
to check if categories overlap or are categories of each other. When applied
to a set of leaf categories, the sum of the category IDs is the ID of the
parent category.

For this to work, every category group needs IDs that no other group uses, otherwise
sums of IDs from different groups can coincide. IDs currently in use or reserved:

    1, 2                      channel (1e, 1m)
    10, 20                    top-tag (0t, 1t)
    100, 200                  chi2 (chi2pass, chi2fail)
    1000 ... 4000             cos(theta*) bins
    10000 ... 40000           number of jets (0j ... 3j)
    50000, 60000              1b, 2b (commented out below, not defined yet)
    100000 ... 9_900_000      DNN categories, one per ML node (kwargs_fn_dnn adds the parent ID)
    10_000_000                pt_high (only combined with channel and top-tag)
    100_000_001 ...           entanglement regions (standalone, overlapping, not combined)
    200_000_000               nosel (standalone, not combined)

Before adding a category group, take the next free range from this list and add it here.
"""

import law
import order as od

from columnflow.ml import MLModel
from columnflow.config_util import create_category_combinations, CategoryGroup

from mtt.ml.categories import register_ml_selectors

logger = law.logger.get_logger(__name__)


def name_fn(categories: dict[str, od.Category]):
    """Naming function for automatically generated combined categories."""
    return "__".join(
        cat.name for cat in categories.values()
        if cat.name is not None
    )


def kwargs_fn(categories: dict[str, od.Category]):
    """Customization function for automatically generated combined categories."""
    return {
        "id": sum(cat.id for cat in categories.values()),
        "selection": [cat.selection for cat in categories.values()],
        "label": ", ".join(
            cat.label for cat in categories.values()
        ),
    }


def add_categories_selection(config: od.Config) -> None:
    """
    Adds categories to a *config* that are available after the selection step.
    """
    config.add_category(
        name="incl",
        id=0,
        selection="sel_incl",
        label="inclusive",
    )

    # top category for electron channel
    config.add_category(
        name="1e",
        id=1,
        selection="sel_1e",
        label="1e",
        #channel=config.get_channel("e"),  # noqa
    )

    # top category for muon channel
    config.add_category(
        name="1m",
        id=2,
        selection="sel_1m",
        label=r"1$\mu$",
        #channel=config.get_channel("mu"),  # noqa
    )

    # number of top tags
    config.add_category(
        name="0t",
        id=10,
        selection="sel_0t",
        label=r"0t",
    )
    config.add_category(
        name="1t",
        id=20,
        selection="sel_1t",
        label=r"1t",
    )

    # high-pt lepton regime (the only one the lepton-jet 2D cut applies to)
    # ID outside the 7-digit scheme (1b / 2b below are reserved at 50000 / 60000, DNN categories use the digits above)
    config.add_category(
        name="pt_high",
        id=10_000_000,
        selection="sel_pt_high",
        label=r"high $p_{T}$",
    )

    # number of jets
    config.add_category(
        name="0j",
        id=10000,
        selection="sel_0j",
        label=r"0j",
    )
    config.add_category(
        name="1j",
        id=20000,
        selection="sel_1j",
        label=r"1j",
    )
    config.add_category(
        name="2j",
        id=30000,
        selection="sel_2j",
        label=r"2j",
    )
    config.add_category(
        name="3j",
        id=40000,
        selection="sel_3j",
        label=r">=3j",
    )
    # config.add_category(
    #     name="1b",
    #     id=50000,
    #     selection="sel_1b",
    #     label=r"1b",
    # )
    # config.add_category(
    #     name="2b",
    #     id=60000,
    #     selection="sel_2b",
    #     label=r"2b",
    # )

    # -- combined categories

    category_groups = {
        "lepton": CategoryGroup(["1e", "1m"], is_complete=True, has_overlap=False),
        "n_top_tags": CategoryGroup(["0t", "1t"], is_complete=False, has_overlap=False),
        "n_jets": CategoryGroup(["0j", "1j", "2j", "3j"], is_complete=True, has_overlap=False),
        #"n_jets": CategoryGroup(["0j", "1j", "2j", "3j", "1b", "2b"], is_complete=True, has_overlap=False),
    }

    create_category_combinations(config, category_groups, name_fn, kwargs_fn=kwargs_fn, parent_mode="safe")

    # high-pt combinations (e.g. 1m__0t__pt_high), in a separate call on purpose: an incomplete
    # group is required in every combination it takes part in, so adding it to the groups above
    # would replace 1m__0t, 1e__1t, ... (the default categories) by their pt_high versions
    category_groups_pt = {
        "lepton": CategoryGroup(["1e", "1m"], is_complete=True, has_overlap=False),
        "n_top_tags": CategoryGroup(["0t", "1t"], is_complete=False, has_overlap=False),
        "pt_regime": CategoryGroup(["pt_high"], is_complete=False, has_overlap=False),
    }

    create_category_combinations(config, category_groups_pt, name_fn, kwargs_fn=kwargs_fn, parent_mode="safe")
    # standalone category containing every event that reaches it, without any requirement. Not
    # combined with the groups above, and outside the 7-digit numbering scheme. Intended for the
    # `no_selection` selector (mtt.selection.no_selection), where events without a selected
    # lepton belong to none of the categories above; with the default selector it simply
    # contains all selected events.
    config.add_category(
        name="nosel",
        id=200_000_000,
        selection="sel_incl",
        label="no selection",
    )


def add_categories_production(config: od.Config) -> None:
    """
    Adds categories to a *config* that are available after the feature
    production step.
    """
    # only run if not already done
    logger.debug(f"config.x.added_categories_production: {getattr(config.x, 'added_categories_production', False)}")
    if getattr(config.x, "added_categories_production", False):
        logger.debug("Production categories have already been added to config, skipping...")
        return
    logger.debug("Adding production categories to config using 'add_categories_production'...")

    # -- atomic categories

    # categorization from cut on chi2
    chi2_max = config.x.categorization.chi2_max
    config.add_category(
        name="chi2pass",
        id=100,
        selection="sel_chi2pass",
        label=rf"$\chi^2 < {chi2_max}$",
    )
    config.add_category(
        name="chi2fail",
        id=200,
        selection="sel_chi2fail",
        label=rf"$\chi^2 \geq {chi2_max}$",
    )

    # categories corresponding to cos(theta*) bins
    config.add_category(
        name="acts_0_5",
        id=1000,
        selection="sel_acts_0_5",
        label=r"$|{cos}(\theta^*)| < 0.5$",
    )
    config.add_category(
        name="acts_5_7",
        id=2000,
        selection="sel_acts_5_7",
        label=r"$0.5 < |{cos}(\theta^*)| < 0.7$",
    )
    config.add_category(
        name="acts_7_9",
        id=3000,
        selection="sel_acts_7_9",
        label=r"$0.7 < |{cos}(\theta^*)| < 0.9$",
    )
    config.add_category(
        name="acts_9_1",
        id=4000,
        selection="sel_acts_9_1",
        label=r"$0.9 < |{cos}(\theta^*)| < 1.0$",
    )

    # -- combined categories

    category_groups = {
        "lepton": CategoryGroup(["1e", "1m"], is_complete=True, has_overlap=False),
        "n_top_tags": CategoryGroup(["0t", "1t"], is_complete=False, has_overlap=False),
        "chi2": CategoryGroup(["chi2pass", "chi2fail"], is_complete=True, has_overlap=False),
        "cos_theta_star": CategoryGroup(
            ["acts_0_5", "acts_5_7", "acts_7_9", "acts_9_1"],
            is_complete=True,
            has_overlap=False,
        ),
    }

    create_category_combinations(config, category_groups, name_fn, kwargs_fn=kwargs_fn, parent_mode="all")

    # standalone (overlapping) entanglement regions
    add_categories_entanglement(config)

    # add tag to config to indicate that production categories have been added
    config.x.added_categories_production = True
    logger.debug(f"config.x.added_categories_production: {config.x.added_categories_production}")


def add_categories_entanglement(config: od.Config) -> None:
    """
    Adds the phase-space regions of the entanglement summary plot (Fig. 131 of AN2023_120) to a
    *config* as standalone root categories, available after the feature production step.

    Unlike the other categories, these regions overlap (an event can carry several of their
    IDs), so they are kept outside the ID numbering scheme above and are not combined with other
    category groups. They are consumed by the ``stack_entanglement_regions`` hist hook (see
    ``config.x.entanglement_regions``) and ``mtt.plotting.plot_functions.plot_entanglement_summary``.
    """
    regions = [
        ("ent_pt_lt50", r"$p_{T}(t) < 50$ GeV"),
        ("ent_mtt_lt400", r"$m(t\bar{t}) < 400$ GeV"),
        ("ent_mtt_gt800_acts_lt0p4", r"$m(t\bar{t}) > 800$ GeV" + "\n" + r"$|\cos(\theta)| < 0.4$"),
        ("ent_mtt_gt1000_acts_lt0p4", r"$m(t\bar{t}) > 1000$ GeV" + "\n" + r"$|\cos(\theta)| < 0.4$"),
    ]
    for i, (name, label) in enumerate(regions, start=1):
        if config.has_category(name):
            continue
        config.add_category(
            name=name,
            # outside the 7-digit numbering scheme to avoid clashes with combined categories
            id=100_000_000 + i,
            selection=f"sel_{name}",
            label=label,
        )


def add_categories_ml(config: od.Config, ml_model_inst: MLModel) -> None:
    """
    Adds categories to a *config* that are available after the machine learning step.
    """
    # only run if not already done
    if getattr(config.x, "added_categories_ml", False):
        logger.debug("ML categories have already been added to config, skipping...")
        return
    logger.debug("Adding ML categories to config using 'add_categories_ml'...")

    # non-ml categories must have been added already
    if getattr(config.x, "added_categories_production", False) is not True:
        logger.debug("Production categories not yet present in config, adding them first in 'add_categories_ml'...")
        add_categories_production(config)

    # -- register category selectors
    # if not already done, get the ml_model instance
    if isinstance(ml_model_inst, str):
        ml_model_inst = MLModel.get_cls(ml_model_inst)(config)

    register_ml_selectors(ml_model_inst)

    # -- atomic categories

    # get output categories from ML model
    dnn_categories = []
    for i, proc in enumerate(ml_model_inst.train_nodes.keys()):
        try:

            cat = config.add_category(
                name=f"dnn_{proc}",
                id=(i + 1) * 100000,
                selection=f"sel_dnn_{proc}",
                label=f"dnn_{proc}",
            )
        except:
            logger.debug(f"Category dnn_{proc} already exists in config, retrieving it")
            cat = config.get_category(f"dnn_{proc}")
        dnn_categories.append(cat)

    # fixed numbering scheme for ML categories
    def kwargs_fn_dnn(categories: dict[str, od.Category]):
        """
        Customization function for automatically generated combined ML categories,
        with fixed numbering scheme: 10000 * (1 + proc_id) + parent_category_id

        NOTE: this numbering scheme is required in order for the MLEvaluation task
        to produce the expected results.
        """

        # determine name of parent category
        name_cat_no_dnn = name_fn(
            {
                group: category
                for group, category in categories.items()
                if group != "dnn"
            },
        )

        # raise if parent category has not been added yet
        if not config.has_category(name_cat_no_dnn):
            name_cat = name_fn(
                {
                    group: category
                    for group, category in categories.items()
                },
            )
            raise Exception(
                f"cannot compute ID for ML category '{name_cat}': "
                f"parent category '{name_cat_no_dnn}' does not exist",
            )

        # determined ID of parent category
        id_cat_no_dnn = config.get_category(name_cat_no_dnn).id

        return {
            "id": categories["dnn"].id + id_cat_no_dnn,
            "selection": [cat.selection for cat in categories.values()],
            "label": ", ".join(
                cat.label for cat in categories.values()
            ),
        }

    # -- combined categories

    category_groups = {
        "lepton": CategoryGroup(["1e", "1m"], is_complete=True, has_overlap=False),
        "n_top_tags": CategoryGroup(["0t", "1t"], is_complete=False, has_overlap=False),
        "chi2": CategoryGroup(["chi2pass", "chi2fail"], is_complete=True, has_overlap=False),
        "n_jets": CategoryGroup(["0j", "1j", "2j", "3j"], is_complete=True, has_overlap=False),
        #"n_jets": CategoryGroup(["0j", "1j", "2j", "3j", "1b", "2b"], is_complete=True, has_overlap=False),
        "cos_theta_star": CategoryGroup(
            ["acts_0_5", "acts_5_7", "acts_7_9", "acts_9_1"],
            is_complete=True,
            has_overlap=False,
        ),
        "dnn": CategoryGroup(dnn_categories, is_complete=True, has_overlap=False),
    }

    create_category_combinations(
        config,
        category_groups,
        name_fn,
        kwargs_fn=kwargs_fn_dnn,
        skip_existing=True,
        parent_mode="all",
    )

    config.x.added_categories_ml = True
