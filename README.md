# saltwater

Does Zubrin's nuclear salt-water rocket reach a steady reaction zone? A coupled steady-state reactor-physics study.

Zubrin's 1991 concept runs a uranium-salt solution out of an absorbing tube bundle and lets it go critical in the open. A 2024 Cambridge study with a one-dimensional, one-group diffusion model reportedly found the baseline does not hold a steady critical zone, because the water flashes to steam and moderation is lost, and said its own verdict is inconclusive without continuous-energy transport coupled to the fluid solve. This repository is that steady-state question, done with open reactor-analysis tools and validated component by component. Scope: steady and quasi-steady coupled neutronics and thermal hydraulics, as for liquid-fuel reactors. Not in scope: transient radiation hydrodynamics of prompt-supercritical assemblies.

## Where things are

- `START.md`: the first hard problem and what to read first.
- `sources/`: the finds this came from, as collected on 2026-11-27 in [nextember](https://github.com/emberian/nextember). Quoted posts are primary; the commentary around them is not.
- `TERMINAL.md`: how to start a working session here.

Nothing here has been built yet. Every outside fact in `sources/` is unchecked until a file here says who checked it and against what.
