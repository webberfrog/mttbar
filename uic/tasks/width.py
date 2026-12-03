# coding: utf-8

"""
Law task that builds the top-width templates and keeps them in columnflow's output store.

`PlotWidthTemplates` is `PlotVariables2D` with two changes, so everything else (requirements, loading of the merged
histograms, process and category selection, hist hooks, the arguments of the plot tasks) is the plot task's own:

- the default plot function is `uic.plotting.plot_functions_templates.plot_width_template_set`, which builds the
  template set of all Gamma values from the 3D histogram (gen m_t, gen m_tbar, reco observable) and draws a few of them;
- the template file (`.npz`) is a declared output of the task, next to the plot, with the same naming scheme, and the
  task hands its path to the plot function. Because the file is an output, law treats the task as done only when it
  exists, `--remove-output` removes it with the plots, and a later task (the fit) can require it.

Usage (one category and one observable per call, see scripts/top_width/width_templates.sh):

.. code-block:: bash

    law run cf.PlotWidthTemplates --version tw_v1 --datasets tt_sl_powheg --processes tt_sl --categories incl \\
        --producers default --hist-producer all_weights \\
        --variables gen_mt_tmpl-gen_mtbar_tmpl-mlb_btagged

The files end up in the store next to the plots, as
`.../cf.PlotWidthTemplates/<config>/<calibrators>/.../datasets_<datasets>/<version>/
templates__proc_<processes>__cat_<category>__var_<variables>.npz`.
"""

from __future__ import annotations

from columnflow.tasks.framework.plotting import PlotBase
from columnflow.tasks.plotting import PlotVariables2D


class PlotWidthTemplates(PlotVariables2D):
    """
    Width templates of the signal for the whole Gamma grid, one `.npz` file per category and observable
    (see `uic.plotting.plot_functions_templates` for the method and the content of the file), plus a plot.
    """

    # the plot function that builds the templates; can still be overridden with --plot-function
    plot_function = PlotBase.plot_function.copy(
        default="uic.plotting.plot_functions_templates.plot_width_template_set",
        add_default_to_description=True,
    )

    def output(self):
        # the plots of the base task: {"plots": [one target per file type]}
        outputs = super().output()

        # the template file: named like the plots, i.e. from the same parts (processes, category, variable, hooks,
        # suffix), but starting with "templates" and ending with ".npz". `get_plot_names` returns the names for all
        # file types ("name.png", "name.pdf", ...); we take the first and replace the extension.
        stem = self.get_plot_names("templates")[0].rsplit(".", 1)[0]
        outputs["templates"] = self.target(f"{stem}.npz")

        return outputs

    def get_plot_parameters(self):
        # the parameters that are passed on to the plot function as keyword arguments
        params = super().get_plot_parameters()

        # tell the plot function where to write the template file: exactly the path of our declared output
        params["template_path"] = self.output()["templates"].abspath

        return params
