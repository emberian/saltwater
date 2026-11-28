# saltwater

Does Zubrin's nuclear salt-water rocket reach a steady reaction zone? A coupled steady-state reactor-physics study.

Zubrin's concept (AIAA 90-2371, 1990; JBIS 44, 371-376, 1991) runs a uranium-salt solution out of an absorbing tube bundle and lets it go critical in the open. His own calculation is a one-group, constant-density diffusion solution; the fission yield, and so the headline performance, is assumed, and he says a coupled code was beyond his resources. A 2024 Cambridge study (Kraus, Read, Shwageraus) with a one-dimensional, one-group diffusion model coupled to thermal hydraulics states that his configuration does not reach criticality. Much larger cores do reach critical steady states in their model, with a power ceiling set by boiling: the best case is about 12.7 MN at 91 s specific impulse. Their model has no delayed-neutron precursors, no reflector and no stability analysis, and they ask for dedicated thermal-hydraulic codes and higher-fidelity transport.

The open question: does a flowing fissile solution keep fissioning after it boils? Useful performance needs most of the energy deposited in fluid that has already lost its moderator, which is a transport question about a dense critical zone feeding a dilute one, and a 1D buckling model cannot represent it. Nobody has computed it.

Scope: steady and quasi-steady coupled neutronics and thermal hydraulics, as for liquid-fuel reactors. Not in scope: transient radiation hydrodynamics of prompt-supercritical assemblies.

`sources/00-survey-2026-11-27.md` is the survey these statements come from, with what was read in full and what was not (the 2022 Tennessee paper was not obtained; the Cambridge text was read without its numbers and figures).

## Where things are

- `START.md`: the first hard problem and what to read first.
- `sources/`: the finds this came from, as collected on 2026-11-27 in [nextember](https://github.com/emberian/nextember). Quoted posts are primary; the commentary around them is not.
- `TERMINAL.md`: how to start a working session here.

Nothing here has been built yet. Every outside fact in `sources/` is unchecked until a file here says who checked it and against what.
