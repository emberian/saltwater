# From `04-claude-sf-and-untouched`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 7. The nuclear salt-water rocket that nobody could simulate
Zubrin (1991): a continuous fission detonation in a jet of uranium-salt solution; 6,700 s specific impulse at meganewton thrust.
- **Source.** `sci.space.tech::DnJL4M.D6E%spenford@zoo.toronto.edu`, Henry Spencer, 1996-02-29, reporting Zubrin: ""I took it as far as I could. To do serious work on it, you'd need the sort of simulation programs that the nuclear-weapons labs have. They don't seem to be interested, although if they were, they might not say so."" And `rec.arts.sf.science::3B1FB56A.AEB99DA6@earthling.net`, 2001-06-07, quoting George Herbert: "a number of experts at LANL have apparently off the record stated they're not sure if NSWR will "work" as Zubrin proposed".
- **Why not then.** Coupled time-dependent neutron transport and compressible hydrodynamics in a moving supercritical fluid was weapons-lab code.
- **What changed.** Open Monte Carlo transport (OpenMC) with GPU kinetics, open multiphysics (MOOSE), and ENDF data are public; the problem is unclassified because the geometry is a pipe.
- **The crack.** An open, reproducible, transient neutronics-plus-hydro model of the plume, written so the same specification gives a bit-identical run on any box, with interval bounds on k-effective along the jet. The check is a yes or no that thirty years of forum argument did not produce: does the detonation front stand off the nozzle or run up the feed line.
- **Opens.** The same code answers Orion pulse units, Mini-Mag Orion, fission-fragment and gas-core designs: the whole "torchship" shelf of Atomic Rockets moves from quoted numbers to runs.
