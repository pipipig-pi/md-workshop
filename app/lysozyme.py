from pathlib import Path

from mdp import set_mdp_options, template_text


STRUCTURE = Path(__file__).with_name("demo-1aki.pdb")
TITLE = "Lysozyme in Water · 1AKI"
PRESET = "lysozyme-2018"


def tutorial_mdps():
    """Lemkul, 2018 tutorial 1 (DOI: 10.33011/livecoms.1.1.5068)."""
    temperature = {"tc-grps": "Protein Non-Protein", "tau-t": "0.1 0.1", "ref-t": "300 300"}
    pressure = {"pcoupl": "Parrinello-Rahman", "tau-p": "2.0", "ref-p": "1.0"}
    return {
        template: "; Lysozyme in Water (1AKI) - GROMACS 2018 tutorial preset for this workbench\n"
        + set_mdp_options(template_text(template), changes, keep_comments=False)
        for template, changes in {
            "ions": {"nsteps": 50000},
            "em_steep": {"nsteps": 50000},
            "em_cg": {},
            "nvt": {**temperature, "nsteps": 50000, "gen-temp": 300},
            "npt": {**temperature, **pressure, "nsteps": 50000},
            "md": {**temperature, **pressure, "nsteps": 500000, "nstxout": 0, "nstvout": 0,
                   "nstxout-compressed": 5000, "nstenergy": 5000, "nstlog": 5000,
                   "refcoord-scaling": "com"},
        }.items()
    }
