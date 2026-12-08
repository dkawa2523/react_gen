"""Shared content of Figure 0, drawn by overview.py (SVG/PDF/PNG) and overview_pptx.py (PPTX).

Labels use Matplotlib mathtext for symbols: $\\Delta H$, $\\Delta_{\\rm f}H$, e$^{-}$.
The layers, their evidence sources and Psi4 operations follow
docs/input_reference.md, docs/data_sources.md and docs/computation_design.md.
Verdict marks are schematic: P pass, F fail, U unknown, N not applicable.
"""

SUBTITLE = "From feed gases to an assessed reaction set for plasma and fluid models"

# Strands (candidates) that pass the selection; the others are held or excluded.
DELIVERED = (0, 1, 4)

# Source kinds: local and file are read from data.initial; online and library
# are queried only when configured; input is a value the user writes in the config.
LAYERS = (
    # key, title, responsibility, schematic verdicts, mode, source rows, calculation rows
    ("balance", "Balance & form", "elements · charge · process roles", "PPPPP", "always", (), ()),
    (
        "state",
        "State",
        "identity · existence · e$^{-}$ binding",
        "PPPUP",
        "default",
        ((("states", "local"), ("PubChem", "online"), ("NIST ASD", "online")),),
        ((("endpoints", "anion EA"),),),
    ),
    (
        "thermo",
        "Thermochemistry",
        "$\\Delta H$ · $\\Delta H$\N{DEGREE SIGN}$(T)$ · $\\Delta G$\N{DEGREE SIGN}$(T)$",
        "PUPUN",
        "default",
        (
            (("$\\Delta_{\\rm f}H$, NASA7", "local"), ("NASA7 files", "file")),
            (("WebBook", "online"), ("chemicals", "library")),
        ),
        ((("thermal", "RRHO at T, p°"),), (("endpoints", r"$\Delta_{\rm f}H$"),)),
    ),
    (
        "energy",
        "Intrinsic energy",
        r"0 K $\Delta E$ · thresholds · IE / EA",
        "PPFUP",
        "default",
        (
            (("levels, IE", "local"), ("NIST ASD", "online")),
            (("WebBook", "online"), ("mendeleev", "library"), ("ExoMol", "file")),
        ),
        ((("endpoints", r"$\Delta E$, IE, EA"),), (("electronic", ""), ("levels", "excited"))),
    ),
    (
        "evidence",
        "Reaction evidence",
        "channel reported by a source",
        "PUUPU",
        "default",
        ((("channel records", "local"),),),
        (),
    ),
    (
        "collision",
        "Collision",
        "incident energy vs threshold",
        "PNFUP",
        "optional",
        ((("masses", "local"), ("your E, frame", "input")),),
        (),
    ),
    (
        "sigma",
        "Cross section",
        r"$\sigma(E)$ usable for the channel",
        "PUNUP",
        "optional",
        ((("$\\sigma(E)$ datasets", "local"),),),
        (),
    ),
    (
        "rate",
        "Rate coefficient",
        r"$k(T)$ usable in the model",
        "UUNPU",
        "optional",
        ((("$k(T)$ datasets", "local"),),),
        (),
    ),
)
