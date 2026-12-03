# coding: utf-8

"""
Definition of variables.
"""

import itertools
import numpy as np
import order as od

from columnflow.columnar_util import EMPTY_FLOAT
from columnflow.util import maybe_import

ak = maybe_import("awkward")


def add_variables(config: od.Config) -> None:
    """
    Adds all variables to a *config*.
    """
    config.add_variable(
        name="mc_weight",
        expression="mc_weight",
        binning=(200, -10, 10),
        x_title="MC weight",
        y_title="Events",
    )
    config.add_variable(
        name="event",
        expression="event",
        binning=(1, 0, 1e9),
        x_title="Event ID",
    )

    # Event properties
    config.add_variable(
        name="n_jet",
        binning=(11, -0.5, 10.5),
        x_title="Number of jets",
    )
    config.add_variable(
        name="n_bjet",
        binning=(11, -0.5, 10.5),
        x_title="Number of b jets",
    )
    config.add_variable(
        name="n_lightjet",
        binning=(11, -0.5, 10.5),
        x_title="Number of light jets",
    )
    config.add_variable(
        name="n_electron",
        binning=(11, -0.5, 10.5),
        x_title="Number of electrons",
    )
    config.add_variable(
        name="n_muon",
        binning=(11, -0.5, 10.5),
        x_title="Number of muons",
    )

    # Object properties

    # Jets (4 pt-leading jets)
    for i in range(4):
        for obj in ("Jet", "FatJet"):
            config.add_variable(
                name=f"{obj.lower()}{i+1}_pt",
                expression=f"{obj}.pt[:,{i}]",
                null_value=EMPTY_FLOAT,
                binning=(40, 0., 400.),
                unit="GeV",
                x_title=rf"{obj} {i+1} $p_{{T}}$",
            )
            config.add_variable(
                name=f"{obj.lower()}{i+1}_eta",
                expression=f"{obj}.eta[:,{i}]",
                null_value=EMPTY_FLOAT,
                binning=(50, -2.5, 2.5),
                x_title=rf"{obj} {i+1} $\eta$",
            )
            config.add_variable(
                name=f"{obj.lower()}{i+1}_phi",
                expression=f"{obj}.phi[:,{i}]",
                null_value=EMPTY_FLOAT,
                binning=(40, -3.2, 3.2),
                x_title=rf"{obj} {i+1} $\phi$",
            )

    config.add_variable(
        name="fatjet_tau32",
        expression=lambda events: events.FatJet["tau3"] / events.FatJet["tau2"],
        binning=(24 // 2, 0, 1.2),
        x_title=r"FatJet $\tau_{{32}}$",
        aux={
            "inputs": {"FatJet.tau3", "FatJet.tau2"},
            "short_label": "$\tau_{3}/\tau_{2}$",
        },
    )

    config.add_variable(
        name="fatjet_tau21",
        expression=lambda events: events.FatJet["tau2"] / events.FatJet["tau1"],
        binning=(24 // 2, 0, 1.2),
        x_title=r"FatJet $\tau_{{21}}$",
        aux={
            "inputs": {"FatJet.tau2", "FatJet.tau1"},
            "short_label": "$\tau_{2}/\tau_{1}$",
        },
    )

    config.add_variable(
        name="fatjet_tau1",
        expression="FatJet.tau1",
        binning=(24 // 2, 0, 1.2),
        x_title=r"FatJet $\tau_{1}$",
    )
    config.add_variable(
        name="fatjet_tau2",
        expression="FatJet.tau2",
        binning=(24 // 2, 0, 1.2),
        x_title=r"FatJet $\tau_{2}$",
    )
    config.add_variable(
        name="fatjet_tau3",
        expression="FatJet.tau3",
        binning=(24 // 2, 0, 1.2),
        x_title=r"FatJet $\tau_{3}$",
    )

    # Leptons
    for obj in ["Electron", "Muon"]:
        config.add_variable(
            name=f"{obj.lower()}_pt",
            expression=f"{obj}.pt[:,0]",
            null_value=EMPTY_FLOAT,
            binning=(40, 0., 400.),
            unit="GeV",
            x_title=obj + r" $p_{T}$",
        )
        config.add_variable(
            name=f"{obj.lower()}_phi",
            expression=f"{obj}.phi[:,0]",
            null_value=EMPTY_FLOAT,
            binning=(40, -3.2, 3.2),
            x_title=obj + r" $\phi$",
        )
        config.add_variable(
            name=f"{obj.lower()}_eta",
            expression=f"{obj}.eta[:,0]",
            null_value=EMPTY_FLOAT,
            binning=(50, -2.5, 2.5),
            x_title=obj + r" $\eta$",
        )
        config.add_variable(
            name=f"{obj.lower()}_mass",
            expression=f"{obj}.mass[:,0]",
            null_value=EMPTY_FLOAT,
            binning=(40, -3.2, 3.2),
            x_title=obj + " mass",
        )

    # MET
    config.add_variable(
        name="met_pt",
        expression="MET.pt",
        null_value=EMPTY_FLOAT,
        binning=(40, 0., 400.),
        unit="GeV",
        x_title=r"MET",
    )
    config.add_variable(
        name="met_phi",
        expression="MET.phi",
        null_value=EMPTY_FLOAT,
        binning=(40, -3.2, 3.2),
        x_title=r"MET $\phi$",
    )
    config.add_variable(
        name="puppi_met_pt",
        expression="PuppiMET.pt",
        null_value=EMPTY_FLOAT,
        binning=(40, 0., 400.),
        unit="GeV",
        x_title=r"MET",
    )
    config.add_variable(
        name="puppi_met_phi",
        expression="PuppiMET.phi",
        null_value=EMPTY_FLOAT,
        binning=(40, -3.2, 3.2),
        x_title=r"MET $\phi$",
    )

    # jj features
    config.add_variable(
        name="dijet_mass",
        binning=(40, 0., 400.),
        unit="GeV",
        x_title=r"$m_{jj}$",
    )
    config.add_variable(
        name="dijet_delta_r",
        binning=(40, 0, 5),
        x_title=r"$\Delta R(j_{1},j_{2})$",
    )

    # jet lepton features
    config.add_variable(
        name="jet_lep_pt_rel",
        binning=(40, 0, 400),
        unit="GeV",
        x_title=r"$p_{T}^{rel}$",
    )
    config.add_variable(
        name="jet_lep_delta_r",
        binning=(40, 0, 5),
        x_title=r"$\Delta R(jet, lep)$",
    )
    config.add_variable(
        name="jet_lep_pt_rel_zoom",
        expression="jet_lep_pt_rel",
        binning=(40, 0, 200),
        unit="GeV",
        x_title=r"$p_{T}^{rel}$",
    )
    config.add_variable(
        name="jet_lep_delta_r_zoom",
        expression="jet_lep_delta_r",
        binning=(30, 0, 3),
        x_title=r"$\Delta R(jet, lep)$",
    )

    # ttbar features
    config.add_variable(
        name="chi2",
        expression="TTbar.chi2",
        binning=(100, 0, 600),
        x_title=r"$\chi^2$",
        y_title="Events",
    )
    config.add_variable(
        name="chi2_lt30",
        expression="TTbar.chi2",
        binning=(15, 0, 30),
        x_title=r"$\chi^2$",
        y_title="Events",
    )
    config.add_variable(
        name="chi2_lt100",
        expression="TTbar.chi2",
        binning=(20, 0, 100),
        x_title=r"$\chi^2$",
        y_title="Events",
    )
    config.add_variable(
        name="ttbar_mass",
        expression="TTbar.mass",
        binning=[
            0, 400, 600, 800, 1000, 1200, 1400,
            1600, 1800, 2000, 2200, 2400, 2600,
            2800, 3000, 3200, 3400, 3600, 3800,
            4000, 4400, 4800, 5200, 5600, 6000,
        ],
        unit="GeV",
        x_title=r"$m({t}\overline{t})$",
        y_title="Events",
    )
    config.add_variable(
        name="ttbar_mass_ext",
        expression="TTbar.mass",
        # binning=[
        #     0, 400, 600, 800, 1000, 1200, 1400,
        #     1600, 1800, 2000, 2200, 2400, 2600,
        #     2800, 3000, 3200, 3400, 3600, 3800,
        #     4000, 4400, 4800, 5200, 5600, 6000,
        #     6400, 6800, 7200, 7600, 8000, 8400,
        #     # 8800, 9200, 9600, 10000, 10400, 10800,
        # ],
        binning=(30, 0, 8400),
        unit="GeV",
        x_title=r"$m({t}\overline{t})$",
        y_title="Events",
    )
    config.add_variable(
        name="ttbar_mass_narrow",
        expression="TTbar.mass",
        binning=(100, 400, 4400),
        unit="GeV",
        x_title=r"$m({t}\overline{t})$",
        y_title="Events",
    )
    config.add_variable(
        name="ttbar_mass_1k",
        expression="TTbar.mass",
        binning=(14, 300, 1000),
        unit="GeV",
        x_title=r"$m({t}\overline{t})$",
        y_title="Events",
    )
    config.add_variable(
        name="cos_theta_star",
        expression="TTbar.cos_theta_star",
        binning=(100, -1, 1),
        x_title=r"${cos}(\theta^{*})$",
    )
    config.add_variable(
        name="abs_cos_theta_star",
        expression="TTbar.abs_cos_theta_star",
        binning=(50, 0, 1),
        x_title=r"$|{cos}(\theta^{*})|$",
    )
    for decay in ("had", "lep"):
        for var, var_label, var_unit, var_binning in [
            ("mass", "M", "GeV", (100, 0, 700)),
            ("pt", "p_{T}", "GeV", (50, 0, 800)),
            ("eta", r"\eta", None, (50, -5, 5)),
            ("phi", r"\phi", None, (50, -np.pi, np.pi)),
            ("energy", "E", "GeV", (100, 0, 5000)),
        ]:
            config.add_variable(
                name=f"top_{decay}_{var}",
                expression=f"TTbar.top_{decay}_{var}",
                binning=var_binning,
                unit=var_unit,
                x_title=rf"${var_label}({{t}}_{{{decay}}})$",
            )
        config.add_variable(
            name=f"n_jet_{decay}",
            expression=f"TTbar.n_jet_{decay}",
            binning=(11, -0.5, 10.5),
            x_title=rf"$n_{{AK4 jets}}^{{{decay}}}$",
        )
    config.add_variable(
        name="n_jet_sum",
        expression="TTbar.n_jet_sum",
        binning=(11, -0.5, 10.5),
        x_title=r"$n_{AK4 jets}^{lep+had}$",
    )

    # gen variables
    config.add_variable(
        name="gen_ttbar_mass",
        expression="TTbar.gen_mass",
        binning=config.get_variable("ttbar_mass").binning,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen}$",
        y_title="Events",
    )
    config.add_variable(
        name="gen_ttbar_mass_ext",
        expression="TTbar.gen_mass",
        binning=config.get_variable("ttbar_mass_ext").binning,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen}$",
        y_title="Events",
    )
    config.add_variable(
        name="gen_ttbar_mass_narrow",
        expression="TTbar.gen_mass",
        binning=config.get_variable("ttbar_mass_narrow").binning,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen}$",
        y_title="Events",
    )

    # coarse 5-bin reco/gen m(ttbar) pair for migration-matrix plots
    # (see mtt.plotting.plot_functions_2d.plot_2d_migration)
    mtt_5bin_edges = [0, 500, 750, 1000, 1500, 6000]
    config.add_variable(
        name="mtt_reco_5bin",
        expression="TTbar.mass",
        binning=mtt_5bin_edges,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{reco}$",
        y_title="Events",
    )
    config.add_variable(
        name="mtt_gen_5bin",
        expression="TTbar.gen_mass",
        binning=mtt_5bin_edges,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen}$",
        y_title="Events",
    )

    config.add_variable(
        name="gen_cos_theta_star",
        expression="TTbar.gen_cos_theta_star",
        binning=config.get_variable("cos_theta_star").binning,
        x_title=r"${cos}(\theta^{*}_{gen})$",
    )
    config.add_variable(
        name="gen_abs_cos_theta_star",
        expression="TTbar.gen_abs_cos_theta_star",
        binning=config.get_variable("abs_cos_theta_star").binning,
        x_title=r"$|{cos}(\theta^{*})^{gen}|$",
    )
    for decay in ("had", "lep"):
        config.add_variable(
            name=f"gen_top_{decay}_delta_r",
            expression=f"TTbar.gen_top_{decay}_delta_r",
            binning=(50, 0, 0.4),
            x_title=rf"$\Delta R({{t}}_{{{decay}}}, {{t}}_{{{decay}}}^{{gen}})$",
        )
        config.add_variable(
            name=f"gen_top_{decay}_delta_r_wide",
            expression=f"TTbar.gen_top_{decay}_delta_r",
            binning=(100, 0, 3),
            x_title=rf"$\Delta R({{t}}_{{{decay}}}, {{t}}_{{{decay}}}^{{gen}})$",
        )

        for var, var_label, var_unit in [
            ("mass", "M", "GeV"),
            ("pt", "p_{T}", "GeV"),
            ("eta", r"\eta", None),
            ("phi", r"\phi", None),
        ]:
            config.add_variable(
                name=f"gen_top_{decay}_{var}",
                expression=f"TTbar.gen_top_{decay}_{var}",
                binning=config.get_variable(f"top_{decay}_{var}").binning,
                unit=var_unit,
                x_title=rf"${var_label}({{t}}_{{{decay}}}^{{gen}})$",
            )

    config.add_variable(
        name="gen_ttbar_mass_unmatched_ext",
        expression="GenTTbar.ttbar_mass",
        binning=config.get_variable("ttbar_mass_ext").binning,
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen, unmatched}$",
        y_title="Events",
    )

    config.add_variable(
        name="gen_ttbar_mass_diff",
        expression="GenTTbar.mass_diff",
        binning=(31, -0.01, 0.01),
        unit="GeV",
        x_title=r"$m({t}\overline{t})^{gen, unmatched} - m({t}\overline{t})^{gen}$",
        y_title="Events",
    )

    #uic variables

    config.add_variable(
        name="delta_y",
        expression="TTbar.delta_y",
        binning=(100,-5.0, 5.0),
        unit="GeV",
        x_title=rf"$\Delta y$",
        y_title="Events",
    )

    config.add_variable(
        name="tanh_y",
        expression="TTbar.tanh_y",
        binning=(30,-1.0, 1.0),
        x_title=rf"tanh($\Delta y$)",
        y_title="Events",
    )

    # 18 symmetric bins as in the charge-asymmetry template fit of AN-26-039
    # (see mtt.plotting.plot_functions_asymmetry)
    config.add_variable(
        name="tanh_y_18bin",
        expression="TTbar.tanh_y",
        binning=(18, -1.0, 1.0),
        x_title=rf"tanh($\Delta y$)",
        y_title="Events",
    )

    # gen-level counterpart (MC only); use as the 2D variable `gen_tanh_y-tanh_y_18bin` for the
    # gen-level f reweighting in mtt.plotting.plot_functions_asymmetry
    config.add_variable(
        name="gen_tanh_y",
        expression="TTbar.gen_tanh_y",
        binning=(18, -1.0, 1.0),
        x_title=r"tanh($\Delta y$)$^{gen}$",
        y_title="Events",
    )

    top_kind_labels = {"top": "t", "antitop": r"\overline{t}"}
    for kind, kind_label in top_kind_labels.items():
        for var, var_label, var_unit, var_binning in [
            ("mass", "M", "GeV", (100, 0, 700)),
            ("pt", "p_{T}", "GeV", (50, 0, 800)),
            ("eta", r"\eta", None, (50, -2.5, 2.5)),
            ("phi", r"\phi", None, (50, -np.pi, np.pi)),
        ]:
            config.add_variable(
                name=f"{kind}_{var}",
                expression=f"TTbar.{kind}_{var}",
                binning=var_binning,
                unit=var_unit,
                x_title=rf"${var_label}({{{kind_label}}})$",
            )

    # b-jet from the hadronic top decay (AK4 b-jet in resolved events, AK8 subjet in merged)
    # and from the leptonic top decay (always an AK4 b-jet)
    for decay in ("had", "lep"):
        for var, var_label, var_unit, var_binning in [
            ("mass", "M", "GeV", (50, 0, 100)),
            ("pt", "p_{T}", "GeV", (50, 0, 500)),
            ("eta", r"\eta", None, (50, -2.5, 2.5)),
            ("phi", r"\phi", None, (50, -np.pi, np.pi)),
        ]:
            config.add_variable(
                name=f"bjet_{decay}_{var}",
                expression=f"TTbar.bjet_{decay}_{var}",
                binning=var_binning,
                unit=var_unit,
                x_title=rf"${var_label}(b_{{{decay}}})$",
            )

    config.add_variable(
        name="n_bjet_lep",
        expression="TTbar.n_bjet_lep",
        binning=(4, -0.5, 3.5),
        x_title=r"$N_{b-jets}$ (leptonic top)",
        y_title="Events",
    )

    config.add_variable(
        name="n_bjet_had",
        expression="TTbar.n_bjet_had",
        binning=(4, -0.5, 3.5),
        x_title=r"$N_{b-jets}$ (hadronic top)",
        y_title="Events",
    )

    # entanglement/spin-correlation opening-angle observables (lepton vs hadronic b, each in its own parent top's rest frame, projected onto the nrk helicity basis)
    config.add_variable(
        name="cos_phi",
        expression="TTbar.cos_phi",
        binning=(40, -1.0, 1.0),
        x_title=r"$\cos\varphi$",
        y_title="Events",
    )

    config.add_variable(
        name="cos_phi_tilde",
        expression="TTbar.cos_phi_tilde",
        binning=(40, -1.0, 1.0),
        x_title=r"$\cos\tilde{\varphi}$",
        y_title="Events",
    )

    config.add_variable(
        name="cos_theta",
        expression="TTbar.cos_theta",
        binning=(40, -1.0, 1.0),
        x_title=r"$\cos\theta$",
        y_title="Events",
    )

    # normalized (unit-vector) components of the lepton and hadronic b-jet flight directions,
    # each in its own parent top's rest frame, projected onto the shared (k, n, r) helicity basis
    for obj, obj_label in (("lepton", r"\ell"), ("bjet", "b")):
        for component in ("k", "n", "r"):
            config.add_variable(
                name=f"{obj}_{component}",
                expression=f"TTbar.{obj}_{component}",
                binning=(40, -1.0, 1.0),
                x_title=rf"$\hat{{{component}}} \cdot \hat{{p}}_{{{obj_label}}}$",
                y_title="Events",
            )

    # charge-corrected top/antitop-side counterparts of the lepton_{k,n,r}/bjet_{k,n,r} variables
    # above: each is masked (EMPTY_FLOAT, landing in the underflow bin) outside the event
    # sub-sample -- selected by the lepton charge -- in which it is meaningful. See
    # `mtt.production.ttbar_reco_uic.uic` for the exact definitions. Used by
    # `mtt.plotting.plot_functions.plot_spin_density_matrix` to extract the top/antitop
    # polarization vectors and the spin correlation matrix from expectation values.
    for role, role_label in (("top", "t"), ("atop", r"\bar{t}")):
        for obj, obj_label in (("lepton", r"\ell"), ("bjet", "b")):
            for component in ("k", "n", "r"):
                config.add_variable(
                    name=f"{role}_{obj}_{component}",
                    expression=f"TTbar.{role}_{obj}_{component}",
                    binning=(40, -1.0, 1.0),
                    x_title=(
                        rf"$\hat{{{component}}} \cdot \hat{{p}}_{{{obj_label}}}$ "
                        rf"({role_label} decays via {obj})"
                    ),
                    y_title="Events",
                )

    # gen-level (parton-level) counterparts, filled for gen-level semileptonic (e/mu) events only;
    # the antitop-side ones are projected onto (-k, -n, -r) as in arXiv:1508.05271. `bjet` is the
    # b quark of the hadronically decaying top, `dquark` the down-type quark from its W decay.
    # MC only. See `mtt.production.ttbar_reco_uic.uic`.
    for role, role_label in (("top", "t"), ("atop", r"\bar{t}")):
        for obj, obj_label in (("lepton", r"\ell"), ("bjet", "b"), ("dquark", "d")):
            for component in ("k", "n", "r"):
                config.add_variable(
                    name=f"gen_{role}_{obj}_{component}",
                    expression=f"TTbar.gen_{role}_{obj}_{component}",
                    binning=(40, -1.0, 1.0),
                    x_title=(
                        rf"gen $\hat{{{component}}} \cdot \hat{{p}}_{{{obj_label}}}$ "
                        rf"({role_label} decays via {obj})"
                    ),
                    y_title="Events",
                )

    # cutflow variables

    # Jet properties
    for obj in ("Jet", "FatJet"):
        for i in range(4):
            config.add_variable(
                name=f"cf_{obj.lower()}{i+1}_pt",
                expression=f"cutflow.{obj.lower()}{i+1}_pt",
                binning=(40, 0., 400.),
                unit="GeV",
                x_title=rf"{obj} {i+1} $p_{{T}}$",
            )
            config.add_variable(
                name=f"cf_{obj.lower()}{i+1}_eta",
                expression=f"cutflow.{obj.lower()}{i+1}_eta",
                binning=(50, -2.5, 2.5),
                x_title=rf"{obj} {i+1} $\eta$",
            )

    for obj in ["Electron", "Muon"]:
        config.add_variable(
            name=f"cf_{obj.lower()}_pt",
            expression=f"cutflow.{obj.lower()}_pt",
            binning=(40, 0., 400.),
            unit="GeV",
            x_title=rf"{obj} $p_{{T}}$",
        )
        config.add_variable(
            name=f"cf_{obj.lower()}_eta",
            expression=f"cutflow.{obj.lower()}_eta",
            binning=(50, -2.5, 2.5),
            x_title=rf"{obj} $\eta$",
        )

    # Jet multiplicity
    config.add_variable(
        name="cf_n_jet",
        expression="cutflow.n_jet",
        binning=(11, -0.5, 10.5),
        x_title=r"Number of jets ($p_{T}$ > 30 GeV, $|\eta| < 2.5$, $m({t}\overline{t}) < 500 GeV)",
    )
    config.add_variable(
        name="cf_n_electron",
        expression="cutflow.n_electron",
        binning=(5, -0.5, 4.5),
        x_title=r"Number of electrons",
    )
    config.add_variable(
        name="cf_n_muon",
        expression="cutflow.n_muon",
        binning=(5, -0.5, 4.5),
        x_title=r"Number of muons",
    )
    config.add_variable(
        name="cf_n_toptag",
        expression="cutflow.n_toptag",
        binning=(5, -0.5, 4.5),
        x_title=r"Number of top-tagged AK8 jets",
    )
    config.add_variable(
        name="cf_lhe_ht",
        expression="cutflow.lhe_ht",
        binning=(100, 50., 3000.),
        unit="GeV",
        x_title=r"LHE $H_{T}$",
    )
    config.add_variable(
        name="cf_jet1_pt_more",
        expression="cutflow.jet1_pt",
        binning=(100, 0., 5000.),
        unit="GeV",
        x_title=r"jet 1 $p_{T}$",
    )

    # top-width observables (uic.production.top_width_observables), ranges roughly as in
    # ATLAS arXiv:1709.04207; EMPTY_FLOAT where undefined (see the producer docstrings)
    config.add_variable(
        name="mlb",
        expression="TopWidth.mlb",
        null_value=EMPTY_FLOAT,
        binning=(40, 0., 200.),
        unit="GeV",
        x_title=r"$m_{\ell b}$",
    )
    config.add_variable(
        name="dr_min_bl",
        expression="TopWidth.dr_min_bl",
        null_value=EMPTY_FLOAT,
        binning=(28, 0.4, 3.2),
        x_title=r"$\Delta R_{min}(j_{b}, j_{l})$",
    )
    # Same as previous, but all events that have a non b-tagged jet assigned to the leptonic
    # b-jet are thrown out
    config.add_variable(
        name="mlb_btagged",
        expression="TopWidth.mlb",
        aux={"inputs": {"TopWidth.lep_jet_is_b"}},
        selection=lambda events: events.TopWidth.lep_jet_is_b,
        null_value=EMPTY_FLOAT,
        binning=(40, 0., 200.),
        unit="GeV",
        x_title=r"$m_{\ell b}$ (b-tagger cut)",
    )
    config.add_variable(
        name="dr_min_bl_btagged",
        expression="TopWidth.dr_min_bl",
        aux={"inputs": {"TopWidth.lep_jet_is_b"}},
        selection=lambda events: events.TopWidth.lep_jet_is_b,
        null_value=EMPTY_FLOAT,
        binning=(28, 0.4, 3.2),
        x_title=r"$\Delta R_{min}(j_{b}, j_{l})$ (b-tagger cut)",
    )

    # gen top and antitop masses (MC only), for the width templates: use as the multi-variable
    # `gen_mt-gen_mtbar-mlb_btagged`; uic.plotting.plot_functions_width reweights per gen bin with
    # Breit-Wigner ratios. The names start with `gen_`, which that module uses to find the gen axes.
    # EMPTY_FLOAT (no gen top found) lands in the underflow bin and keeps weight 1.
    for name, label in (("gen_mt", r"m_{t}"), ("gen_mtbar", r"m_{\bar{t}}")):
        config.add_variable(
            name=name,
            expression=f"TopWidth.{name}",
            null_value=EMPTY_FLOAT,
            binning=(90, 150., 195.),
            unit="GeV",
            x_title=rf"${label}^{{gen}}$",
        )

    # same masses, wide range and fine bins (0.1 GeV), to check the Breit-Wigner shape and its tails
    # (uic.plotting.plot_functions_genmass.plot_gen_mass_fit); not meant for the width templates
    for name, label in (("gen_mt", r"m_{t}"), ("gen_mtbar", r"m_{\bar{t}}")):
        config.add_variable(
            name=f"{name}_wide",
            expression=f"TopWidth.{name}",
            null_value=EMPTY_FLOAT,
            binning=(1500, 100., 250.),
            unit="GeV",
            x_title=rf"${label}^{{gen}}$",
        )

    # gen top and antitop masses for the width templates over the range the sample populates (step 0a: 100-244 GeV),
    # with variable bin widths: fine in the peak, coarse in the tails. Used as the 3D variable
    # `gen_mt_tmpl-gen_mtbar_tmpl-mlb_btagged` (or `-mlb`, `-dr_min_bl_btagged`) by
    # uic.plotting.plot_functions_templates. The names start with `gen_`, which the template code uses to tell the gen
    # axes from the reco axis. Events without a gen top (EMPTY_FLOAT) and the far tails fall into the flow bins.
    #   100-150 GeV: 5 GeV, 150-160: 1 GeV, 160-170: 0.5 GeV, 170-175: 0.1 GeV, 175-185: 0.5 GeV, 185-195: 1 GeV,
    #   195-250: 5 GeV  ->  131 bins. The 0.1 GeV peak cells keep the templates of narrow widths accurate: a gen cell
    #   is given its average weight, which is only right if the Breit-Wigner is wider than the cell (checked on toys:
    #   at Gamma = 0.2 GeV the largest bin deviation from exact per-event weights is 1.5 % with 0.5 GeV cells, 0.4 % with
    #   0.1 GeV cells).
    gen_mass_edges = np.round(np.concatenate([
        np.arange(100., 150., 5.), np.arange(150., 160., 1.), np.arange(160., 170., 0.5), np.arange(170., 175., 0.1),
        np.arange(175., 185., 0.5), np.arange(185., 195., 1.), np.arange(195., 250.1, 5.),
    ]), 6)  # rounded to remove float noise like 170.20000000000002
    for name, label in (("gen_mt", r"m_{t}"), ("gen_mtbar", r"m_{\bar{t}}")):
        config.add_variable(
            name=f"{name}_tmpl",
            expression=f"TopWidth.{name}",
            null_value=EMPTY_FLOAT,
            binning=[float(edge) for edge in gen_mass_edges],
            unit="GeV",
            x_title=rf"${label}^{{gen}}$",
        )

    # MC only; assignment purity of the jet used for mlb, values documented in the producer
    # (the 1D plots do not show bin labels, so the axis title carries them; -1 = undefined, underflow)
    config.add_variable(
        name="lep_jet_origin",
        expression="TopWidth.lep_jet_origin",
        # x_discrete builds an integer axis from int(first edge) to int(last edge), last one excluded
        binning=(4, 0, 4),
        x_discrete=True,
        x_title="Leptonic Jet origin: 0 b(lep), 1 b(had), 2 W, 3 none",
    )
    # same, keeping only events where the jet paired with the lepton is b-tagged; the selection is
    # applied per variable in cf.CreateHistograms, and "inputs" makes it read the column
    config.add_variable(
        name="lep_jet_origin_btagged",
        expression="TopWidth.lep_jet_origin",
        selection=lambda events: events.TopWidth.lep_jet_is_b,
        aux={"inputs": {"TopWidth.lep_jet_is_b"}},
        binning=(4, 0, 4),
        x_discrete=True,
        x_title="Tagged jet origin: 0 b(lep), 1 b(had), 2 W, 3 none",
    )

    # Assignment purity of the jet paired with the lepton, with two extra facts folded into one discrete axis
    # (uic.plotting.plot_functions_purity.plot_lep_jet_purity decodes it). MC only, needs the producers
    # `default` (TopWidth.*) and `top_width_truth` (TopWidthTruth.*): --producers default,top_width_truth.
    #   value = origin + 3 * (not reconstructible) * (origin > 0) + 7 * (jet paired with the lepton is b-tagged)
    #   origin: 0 b(lep) [correct], 1 b(had), 2 quark of the hadronic W, 3 none of the four quarks nearby;
    #   "not reconstructible": no jet within the matching radius of the gen b of the leptonic top, so origin 1-3
    #   become 4-6 (an origin-0 jet is reconstructible by definition). Undefined origin (-1) stays -1 (underflow).
    def lep_jet_origin_ext(events):
        origin = events.TopWidth.lep_jet_origin
        not_reco = ~events.TopWidthTruth.b_lep_reco
        value = ak.where((origin > 0) & not_reco, origin + 3, origin)
        value = ak.where(events.TopWidth.lep_jet_is_b, value + 7, value)
        return ak.where(origin < 0, -1, value)

    config.add_variable(
        name="lep_jet_origin_ext",
        expression=lep_jet_origin_ext,
        aux={"inputs": {"TopWidth.lep_jet_origin", "TopWidth.lep_jet_is_b", "TopWidthTruth.b_lep_reco"}},
        binning=(14, 0, 14),
        x_discrete=True,
        x_title="Leptonic jet origin (extended code)",
    )


def add_variables_ml(config: od.Config) -> None:
    """
    Variables specific to machine learning (input variables, output scores, etc..
    """
    # namespace/field under which ML input features are stored
    ns = "MLInput"

    pt_binning_jets = (150 // 2, 0, 3000)
    pt_binning_leptons = (50 // 2, 0, 1000)
    pt_binning_met = (150 // 2, 0, 1500)
    energy_binning_jets = (100 // 2, 0, 5000)
    energy_binning_leptons = (144 // 2, 0, 3000)
    mass_binning_jets = (50 // 2, 0, 300)
    eta_binning = (50 // 2, -2.5, 2.5)
    phi_binning = (30 // 2, -(np.pi + 0.2), (np.pi + 0.2))
    btag_binning = (50 // 2, 0, 1)
    msoftdrop_binning = (50 // 2, 0, 500)
    tau_binning = (24 // 2, 0, 1.2)

    # binning adjusted to AN v12
    v12_pt_binning_jets = (150, 0.0, 3000.0)
    v12_pt_binning_leptons = (50, 0.0, 1000.0)
    v12_pt_binning_met = (150, 0.0, 1500.0)
    v12_energy_binning_jets = (100, 0.0, 5000.0)
    v12_energy_binning_leptons = (150, 0.0, 3000.0)
    v12_mass_binning_jets = (50, 0.0, 300.0)
    v12_eta_binning = (50, -2.5, 2.5)
    v12_phi_binning = (35, -3.5, 3.5)
    v12_btag_binning = (50, 0.0, 1.0)
    v12_msoftdrop_binning = (50, 0.0, 500.0)
    v12_tau_binning = (24, 0.0, 1.2)
    v12_njets_binning = (20, 0.0, 20.0)
    v12_nfatjets_binning = (20, 0.0, 20.0)

    variables = {
        "pt": [(100, 0, 3000), "$p_{T}$", "GeV"],
        "energy": [(100, 0, 5000), "$E$", "GeV"],
        "mass": [(50, 0, 300), "$m$", "GeV"],
        "eta": [(50, -2.5, 2.5), r"$\eta$", None],
        "phi": [(30, -np.pi, np.pi), r"$\phi$", None],
        "btag": [(50, 0, 1), "b-tag score", None],
        "msoftdrop": [(50, 0, 500), "$m_{SD}$", "GeV"],
        "tau21": [(30, 0, 1.2), r"\tau_{21}", None],
        "tau32": [(30, 0, 1.2), r"\tau_{32}", None],
    }
    objects = {
        "jet": "AK4 jet",
        "fatjet": "AK8 jet",
        "lepton": "Lepton",
        "met": "Missing transverse energy",
    }

    config.add_variable(
        name="mli_n_jet",
        expression=f"{ns}.n_jet",
        binning=(20, -0.5, 19.5),
        x_title=r"ML input (# of AK4 jets)",
    )

    config.add_variable(
        name="mli_n_fatjet",
        expression=f"{ns}.n_fatjet",
        binning=(20, -0.5, 19.5),
        x_title=r"ML input (# of AK8 jets)",
    )

    # binning adjusted variables to better compare with AN

    config.add_variable(
        name="mli_AN_lepton_energy",
        expression=f"{ns}.lepton_energy",
        binning=energy_binning_leptons,
        unit="GeV",
        x_title=r"ML input (Lepton $E$)",
    )

    config.add_variable(
        name="mli_AN_lepton_pt",
        expression=f"{ns}.lepton_pt",
        binning=pt_binning_leptons,
        unit="GeV",
        x_title=r"ML input (Lepton $p_{T}$)",
    )

    config.add_variable(
        name="mli_AN_lepton_eta",
        expression=f"{ns}.lepton_eta",
        binning=eta_binning,
        x_title=r"ML input (Lepton $\eta$)",
    )

    config.add_variable(
        name="mli_AN_lepton_phi",
        expression=f"{ns}.lepton_phi",
        binning=phi_binning,
        x_title=r"ML input (Lepton $\phi$)",
    )

    config.add_variable(
        name="mli_AN_met_pt",
        expression=f"{ns}.met_pt",
        binning=pt_binning_met,
        unit="GeV",
        x_title="ML input (Missing transverse $p_{T}$)",
    )

    config.add_variable(
        name="mli_AN_met_phi",
        expression=f"{ns}.met_phi",
        binning=phi_binning,
        x_title=r"ML input (MET $\phi$)",
    )

    for i in range(1, 6):
        config.add_variable(
            name=f"mli_AN_jet_energy_{i}",
            expression=f"{ns}.jet_energy_{i}",
            binning=energy_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $E$)",
        )
        config.add_variable(
            name=f"mli_AN_jet_pt_{i}",
            expression=f"{ns}.jet_pt_{i}",
            binning=pt_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $p_T$)",
        )
        config.add_variable(
            name=f"mli_AN_jet_eta_{i}",
            expression=f"{ns}.jet_eta_{i}",
            binning=eta_binning,
            x_title=rf"ML input (AK4 jet #{i} $\eta$)",
        )
        config.add_variable(
            name=f"mli_AN_jet_phi_{i}",
            expression=f"{ns}.jet_phi_{i}",
            binning=phi_binning,
            x_title=rf"ML input (AK4 jet #{i} $\phi$)",
        )
        config.add_variable(
            name=f"mli_AN_jet_mass_{i}",
            expression=f"{ns}.jet_mass_{i}",
            binning=mass_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $m$)",
        )
        config.add_variable(
            name=f"mli_AN_jet_btag_{i}",
            expression=f"{ns}.jet_btag_{i}",
            binning=btag_binning,
            x_title=f"ML input (AK4 jet #{i} b tag score)",
        )

    for i in range(1, 4):
        config.add_variable(
            name=f"mli_AN_fatjet_energy_{i}",
            expression=f"{ns}.fatjet_energy_{i}",
            binning=energy_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $E$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_pt_{i}",
            expression=f"{ns}.fatjet_pt_{i}",
            binning=pt_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $p_T$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_eta_{i}",
            expression=f"{ns}.fatjet_eta_{i}",
            binning=eta_binning,
            x_title=rf"ML input (AK8 jet #{i} $\eta$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_phi_{i}",
            expression=f"{ns}.fatjet_phi_{i}",
            binning=phi_binning,
            x_title=rf"ML input (AK8 jet #{i} $\phi$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_msoftdrop_{i}",
            expression=f"{ns}.fatjet_msoftdrop_{i}",
            binning=msoftdrop_binning,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $m_{{SD}}$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_tau21_{i}",
            expression=f"{ns}.fatjet_tau21_{i}",
            binning=tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{21}}$)",
        )
        config.add_variable(
            name=f"mli_AN_fatjet_tau32_{i}",
            expression=f"{ns}.fatjet_tau32_{i}",
            binning=tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{32}}$)",
        )

    config.add_variable(
        name="AN_v12_mli_n_jet",
        expression=f"{ns}.n_jet",
        binning=v12_njets_binning,
        x_title=r"ML input (# of AK4 jets) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_n_fatjet",
        expression=f"{ns}.n_fatjet",
        binning=v12_nfatjets_binning,
        x_title=r"ML input (# of AK8 jets) - ANv12",
    )

    # binning adjusted variables to better compare with AN

    config.add_variable(
        name="AN_v12_mli_lepton_energy",
        expression=f"{ns}.lepton_energy",
        binning=v12_energy_binning_leptons,
        unit="GeV",
        x_title=r"ML input (Lepton $E$) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_lepton_pt",
        expression=f"{ns}.lepton_pt",
        binning=v12_pt_binning_leptons,
        unit="GeV",
        x_title=r"ML input (Lepton $p_{T}$) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_lepton_eta",
        expression=f"{ns}.lepton_eta",
        binning=v12_eta_binning,
        x_title=r"ML input (Lepton $\eta$) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_lepton_phi",
        expression=f"{ns}.lepton_phi",
        binning=v12_phi_binning,
        x_title=r"ML input (Lepton $\phi$) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_met_pt",
        expression=f"{ns}.met_pt",
        binning=v12_pt_binning_met,
        unit="GeV",
        x_title="ML input (Missing transverse $p_{T}$) - ANv12",
    )

    config.add_variable(
        name="AN_v12_mli_met_phi",
        expression=f"{ns}.met_phi",
        binning=v12_phi_binning,
        x_title=r"ML input (MET $\phi$) - ANv12",
    )

    for i in range(1, 6):
        config.add_variable(
            name=f"AN_v12_mli_jet_energy_{i}",
            expression=f"{ns}.jet_energy_{i}",
            binning=v12_energy_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $E$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_jet_pt_{i}",
            expression=f"{ns}.jet_pt_{i}",
            binning=v12_pt_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $p_T$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_jet_eta_{i}",
            expression=f"{ns}.jet_eta_{i}",
            binning=v12_eta_binning,
            x_title=rf"ML input (AK4 jet #{i} $\eta$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_jet_phi_{i}",
            expression=f"{ns}.jet_phi_{i}",
            binning=v12_phi_binning,
            x_title=rf"ML input (AK4 jet #{i} $\phi$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_jet_mass_{i}",
            expression=f"{ns}.jet_mass_{i}",
            binning=v12_mass_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK4 jet #{i} $m$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_jet_btagUParTAK4B_{i}",
            expression=f"{ns}.jet_btagUParTAK4B_{i}",
            binning=v12_btag_binning,
            x_title=f"ML input (AK4 jet #{i} UParTAK4B b tag score) - ANv12",
        )

    for i in range(1, 4):
        config.add_variable(
            name=f"AN_v12_mli_fatjet_energy_{i}",
            expression=f"{ns}.fatjet_energy_{i}",
            binning=v12_energy_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $E$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_pt_{i}",
            expression=f"{ns}.fatjet_pt_{i}",
            binning=v12_pt_binning_jets,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $p_T$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_eta_{i}",
            expression=f"{ns}.fatjet_eta_{i}",
            binning=v12_eta_binning,
            x_title=rf"ML input (AK8 jet #{i} $\eta$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_phi_{i}",
            expression=f"{ns}.fatjet_phi_{i}",
            binning=v12_phi_binning,
            x_title=rf"ML input (AK8 jet #{i} $\phi$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_msoftdrop_{i}",
            expression=f"{ns}.fatjet_msoftdrop_{i}",
            binning=v12_msoftdrop_binning,
            unit="GeV",
            x_title=f"ML input (AK8 jet #{i} $m_{{SD}}$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_tau21_{i}",
            expression=f"{ns}.fatjet_tau21_{i}",
            binning=v12_tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{21}}$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_tau32_{i}",
            expression=f"{ns}.fatjet_tau32_{i}",
            binning=v12_tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{32}}$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_tau1_{i}",
            expression=f"{ns}.fatjet_tau1_{i}",
            binning=tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{1}}$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_tau2_{i}",
            expression=f"{ns}.fatjet_tau2_{i}",
            binning=tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{2}}$) - ANv12",
        )
        config.add_variable(
            name=f"AN_v12_mli_fatjet_tau3_{i}",
            expression=f"{ns}.fatjet_tau3_{i}",
            binning=tau_binning,
            x_title=rf"ML input (AK8 jet #{i} $\tau_{{3}}$) - ANv12",
        )

    # -- helper functions

    def add_vars(name, n_max, attrs):
        obj_label = objects.get(name, name)
        for i, attr in itertools.product(range(n_max), attrs):
            # get variable info
            binning, var_label, unit = variables[attr]

            # add variable to config
            config.add_variable(
                name=f"mli_{name}_{attr}_{i}",
                expression=f"{ns}.{name}_{attr}_{i}",
                binning=binning,
                unit=unit,
                x_title=f"ML input ({obj_label} #{i+1} {var_label})",
            )

    def add_vars_single(name, attrs):
        obj_label = objects.get(name, name)
        for attr in attrs:
            # get variable info
            binning, var_label, unit = variables[attr]

            # add variable to config
            config.add_variable(
                name=f"mli_{name}_{attr}",
                expression=f"{ns}.{name}_{attr}",
                binning=binning,
                unit=unit,
                x_title=f"ML input ({obj_label} {var_label})",
            )

    add_vars("jet", 5, ("energy", "pt", "eta", "phi", "mass", "btag"))
    add_vars("fatjet", 3, ("energy", "pt", "eta", "phi", "msoftdrop", "tau21", "tau32"))

    add_vars_single("lepton", ("energy", "pt", "eta", "phi"))
    add_vars_single("met", ("pt", "phi"))
